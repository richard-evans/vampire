//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Sarah Jenkins, Andrea Meo, Matthew Ellis and Richard F L Evans 2017.
//   All rights reserved.
//
//------------------------------------------------------------------------------
//

// C++ standard library headers
#include <cmath>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

// Vampire headers
#include "atoms.hpp"
#include "cells.hpp"
#include "constants.hpp"
#include "create.hpp"
#include "dipole.hpp"
#include "errors.hpp"
#include "material.hpp"
#include "vio.hpp"
#include "vmpi.hpp"
#include "vutil.hpp"

// dipole module headers
#include "internal.hpp"

namespace dipole{

   namespace internal{

      namespace atomistic_fft{

         //------------------------------------------------------------------------------
         // Atomistic dipole field calculated with Fast Fourier Transforms
         //------------------------------------------------------------------------------
         // The dipole field at atom i from all other atoms j is
         //
         //    B_i = (mu_0 / 4 pi) sum_j D(r_ij) . mu_j,   D(r) = (3 r (x) r - r^2 I) / r^5
         //
         // Every atom sits on one site s of the unit cell, in unit cell c, at position
         // r = c.a + d_s (a the unit cell size, d_s the site position). The field at site s
         // in cell c is then a sum of convolutions over unit cells, one for each site t:
         //
         //    B_s(c) = sum_t sum_c' K_st(c - c') . mu_t(c'),   K_st(R) = D(R.a + d_s - d_t)
         //
         // because K_st depends only on the difference of the unit cells c - c'. Each
         // convolution is a product in Fourier space, so
         //
         //    B_s = iFFT[ sum_t FFT(K_st) . FFT(mu_t) ]
         //
         // with a grid of unit cells for each site. This is exact for any unit cell, any
         // moment on any site (alloys, multilayers, vacancies, non-magnetic sites are zero)
         // and any shape. Along open (non-periodic) directions of n unit cells the grid is
         // padded with zeros to at least 2n - 1 points, so that the circular convolution of
         // the FFT is the exact (linear) lattice sum; the size is rounded up to one with no
         // prime factors above 7, as FFTW is slow for large prime factors (a grid of
         // 2 x 41 points takes some 20 times longer than one of 81). Along periodic
         // directions the grid is the periodic system and the sum is over the nearest image
         // of each atom (no Ewald sum); where the two nearest images are both at half the
         // system size, each counts with weight 1/2.
         //
         // The source sites s, t are the sites holding magnetic atoms. K_ts(R) = K_st(-R),
         // so FFT(K_ts) = conj(FFT(K_st)) and only the pairs s <= t are stored, each with
         // the 6 components of the symmetric tensor.
         //
         // With dipole:non-magnetic-sensors, the field is also calculated at the kept
         // non-magnetic atoms, which have no moment and so never contribute to the field.
         // Those on a source site read the field of that site's grid. Sites holding only
         // non-magnetic atoms (sensor sites r) get their own field grids, from tensors
         // K_rt(R) = D(R.a + d_r - d_t) for every source site t (no forward transforms, as
         // their moments are zero). The field sites f are the source sites, then the
         // sensor sites.
         //
         // The atom's own moment (s = t, R = 0) is excluded from the sum; the self term
         // (2/3) mu_0 mu_s / V_atom is added per atom, as in the atomistic solver.
         //
         // Each update costs 3 n_s forward and 3 (n_s + n_r) inverse FFTs of the unit cell
         // grid and (n_s + n_r) n_s tensor products per wave vector (n_s the number of
         // source sites, n_r the number of sensor sites).
         //
         // Real space arrays use the padded FFTW layout, [x][y][z, padded to 2 (Nz/2+1)]
         // [site][component], as FFTW-MPI requires. The grid is divided between the
         // processes in slabs of x planes, and the moments and fields of the atoms are
         // exchanged with the processes holding their grid points, with the functions in
         // fft_atomistic_serial.cpp (one process holds the whole grid) and
         // fft_atomistic_parallel.cpp (FFTW-MPI).
         //------------------------------------------------------------------------------
         #ifdef FFT

         // index of the 6 stored components of a symmetric tensor: xx xy xz yy yz zz
         const int tensor_component[3][3] = { {0, 1, 2}, {1, 3, 4}, {2, 4, 5} };

         //------------------------------------------------------------------------------
         // Dipole tensor K(R) = norm * D(R.a + offset) for the grid point idx, where offset is
         // the difference of the two site positions (Angstroms). Along periodic directions the
         // nearest image is used, and where both images are at half the system size each has
         // weight 1/2. Along open directions the padding grid points (|R| >= number of cells)
         // are never a displacement between atoms and are set to zero, as is zero displacement
         // (the atom itself).
         //------------------------------------------------------------------------------
         void dipole_tensor(const int idx[3],            // grid point
                            const double offset[3],      // site position difference d_s - d_t (A)
                            const double a[3],           // unit cell size (A)
                            const int grid[3],           // grid size (unit cells)
                            const int cells_unpadded[3], // number of unit cells along each direction
                            const double norm,           // prefactor and FFT normalisation
                            double K[6]){                // tensor components xx xy xz yy yz zz

            for(int c = 0; c < 6; c++) K[c] = 0.0;

            // displacement along each direction: one value, or along a periodic direction where
            // both images are at half the system size, the two images +L/2 and -L/2
            double x[3][2];
            int num_images[3];
            for(int d = 0; d < 3; d++){
               num_images[d] = 1;
               if(cs::pbc[d]){
                  // nearest periodic image of the displacement
                  const double L = double(grid[d]) * a[d];
                  const double xd = double(idx[d]) * a[d] + offset[d];
                  x[d][0] = xd - L * std::floor(xd / L + 0.5); // in [-L/2, L/2)
                  if(std::abs(std::abs(x[d][0]) - 0.5*L) < 1.0e-9*L){
                     x[d][0] = -0.5*L;
                     x[d][1] =  0.5*L;
                     num_images[d] = 2;
                  }
               }
               else{
                  // displacement R in unit cells, R = 0 .. n-1 at the start of the grid and
                  // -(n-1) .. -1 at the end; the points between are padding
                  const int n = cells_unpadded[d];
                  if(idx[d] >= n && idx[d] <= grid[d] - n) return;
                  const int R = (idx[d] < n) ? idx[d] : idx[d] - grid[d];
                  x[d][0] = double(R) * a[d] + offset[d];
               }
            }

            const double weight = 1.0 / double(num_images[0]*num_images[1]*num_images[2]);

            for(int ix = 0; ix < num_images[0]; ix++){
               for(int iy = 0; iy < num_images[1]; iy++){
                  for(int iz = 0; iz < num_images[2]; iz++){

                     const double r[3] = { x[0][ix], x[1][iy], x[2][iz] };
                     const double rsq = r[0]*r[0] + r[1]*r[1] + r[2]*r[2];

                     // exclude the atom itself (same site, same cell)
                     if(rsq < 1.0e-12) continue;

                     const double r5 = weight * norm / (rsq*rsq*std::sqrt(rsq));
                     K[0] += (3.0*r[0]*r[0] - rsq) * r5; // xx
                     K[1] += (3.0*r[0]*r[1]      ) * r5; // xy
                     K[2] += (3.0*r[0]*r[2]      ) * r5; // xz
                     K[3] += (3.0*r[1]*r[1] - rsq) * r5; // yy
                     K[4] += (3.0*r[1]*r[2]      ) * r5; // yz
                     K[5] += (3.0*r[2]*r[2] - rsq) * r5; // zz

                  }
               }
            }

            return;

         }

         //------------------------------------------------------------------------------
         // Smallest grid size at least min with no prime factors above 7 (fast for FFTW)
         //------------------------------------------------------------------------------
         int fast_fft_size(const int min){
            for(int size = min; ; size++){
               int remainder = size;
               const int primes[4] = {2, 3, 5, 7};
               for(int i = 0; i < 4; i++){
                  while(remainder % primes[i] == 0) remainder /= primes[i];
               }
               if(remainder == 1) return size;
            }
         }

         //------------------------------------------------------------------------------
         // Find the unit cell site and the unit cell of each magnetic atom of this process,
         // and of each non-magnetic atom if they are sensors, the number of atoms on each
         // site and the range of unit cells holding them (over all processes). Also sets
         // the atomic moments, zero for non-magnetic materials (as the atomistic solver).
         //------------------------------------------------------------------------------
         void find_atom_sites(const double a[3],                         // unit cell size (A)
                              const std::vector<double>& frac,           // fractional position of each unit cell site
                              std::vector<int>& atom_site,               // site of each atom (-1 if none)
                              std::vector<int64_t>& atom_cell,           // unit cell of each atom
                              std::vector<int>& magnetic_atoms_on_site,  // number of magnetic atoms on each site
                              std::vector<int>& sensor_atoms_on_site,    // number of sensor atoms on each site
                              int64_t cmin[3],                           // range of unit cells holding atoms
                              int64_t cmax[3]){

            const int num_local_atoms = vmpi::num_local_atoms; // without the halo in parallel
            const int num_uc_sites = frac.size() / 3;
            const bool sensors = dipole::internal::non_magnetic_sensors;

            atom_moment.assign(atoms::num_atoms, 0.0);
            atom_site.assign(num_local_atoms, -1);
            atom_cell.assign(3*num_local_atoms, 0);
            magnetic_atoms_on_site.assign(num_uc_sites, 0);
            sensor_atoms_on_site.assign(num_uc_sites, 0);
            for(int d = 0; d < 3; d++){
               cmin[d] =  INT64_MAX;
               cmax[d] = -INT64_MAX;
            }

            // first error found on this process (stops every process after the loop)
            std::string error;

            for(int atom = 0; atom < num_local_atoms; atom++){

               const bool magnetic = mp::material[atoms::type_array[atom]].non_magnetic == 0;
               atom_moment[atom] = magnetic ? atoms::m_spin_array[atom] : 0.0;
               if(!magnetic && !sensors) continue;

               // position in units of the unit cell size
               const double f[3] = { atoms::x_coord_array[atom] / a[0],
                                     atoms::y_coord_array[atom] / a[1],
                                     atoms::z_coord_array[atom] / a[2] };

               // the atom is on site u if f - frac_u is a whole number of unit cells
               for(int u = 0; u < num_uc_sites; u++){
                  int64_t c[3];
                  bool on_site = true;
                  for(int d = 0; d < 3; d++){
                     const double cell = f[d] - frac[3*u+d];
                     c[d] = int64_t(std::round(cell));
                     if(std::abs(cell - double(c[d])) > 1.0e-6) on_site = false;
                  }
                  if(on_site){
                     atom_site[atom] = u;
                     for(int d = 0; d < 3; d++){
                        atom_cell[3*atom+d] = c[d];
                        if(c[d] < cmin[d]) cmin[d] = c[d];
                        if(c[d] > cmax[d]) cmax[d] = c[d];
                     }
                     if(magnetic) magnetic_atoms_on_site[u]++;
                     else sensor_atoms_on_site[u]++;
                     break;
                  }
               }

               if(atom_site[atom] < 0 && error.empty()){
                  std::stringstream message;
                  message << "Error - dipole:solver = atomistic-fft needs every "
                          << (magnetic ? "magnetic" : "non-magnetic sensor")
                          << " atom on a lattice site of the unit cell, but atom " << atom << " at ("
                          << atoms::x_coord_array[atom] << ", " << atoms::y_coord_array[atom] << ", "
                          << atoms::z_coord_array[atom]
                          << ") A is on none of them. Use another dipole solver for this system.";
                  error = message.str();
               }

            }

            stop_on_error(error);

            // totals over all processes
            combine_site_search(cmin, cmax, magnetic_atoms_on_site, sensor_atoms_on_site);

            return;

         }

         //------------------------------------------------------------------------------
         // Number the field sites: the source sites (with magnetic atoms) first, then the
         // sensor sites (with only non-magnetic sensor atoms). Sets num_sites and
         // num_sensor_sites.
         //------------------------------------------------------------------------------
         void number_field_sites(const std::vector<int>& magnetic_atoms_on_site, // magnetic atoms on each site
                                 const std::vector<int>& sensor_atoms_on_site,   // sensor atoms on each site
                                 std::vector<int>& field_site){                  // field site of each site (-1 if none)

            const int num_uc_sites = magnetic_atoms_on_site.size();
            field_site.assign(num_uc_sites, -1);

            num_sites = 0;
            for(int u = 0; u < num_uc_sites; u++){
               if(magnetic_atoms_on_site[u] > 0){
                  field_site[u] = num_sites;
                  num_sites++;
               }
            }

            num_sensor_sites = 0;
            for(int u = 0; u < num_uc_sites; u++){
               if(magnetic_atoms_on_site[u] == 0 && sensor_atoms_on_site[u] > 0){
                  field_site[u] = num_sites + num_sensor_sites;
                  num_sensor_sites++;
               }
            }

            if(num_sites == 0){
               err::fatal("Error - dipole:solver = atomistic-fft found no magnetic atoms");
            }

            // index of the stored tensor of each pair of source sites s <= t
            num_pairs = num_sites*(num_sites+1)/2;
            pair_index.assign(num_sites*num_sites, 0);
            int pair = 0;
            for(int s = 0; s < num_sites; s++){
               for(int t = s; t < num_sites; t++){
                  pair_index[s*num_sites + t] = pair;
                  pair_index[t*num_sites + s] = pair;
                  pair++;
               }
            }

            return;

         }

         //------------------------------------------------------------------------------
         // Grid of unit cells: the periodic system along periodic directions, the cells
         // holding magnetic or sensor atoms padded to at least twice their number less one
         // along open directions. Sets Nx, Ny, Nz and Nz_padded.
         //------------------------------------------------------------------------------
         void choose_grid(const int64_t cmin[3],  // range of unit cells holding atoms
                          const int64_t cmax[3],
                          int cells_unpadded[3],  // number of unit cells along each direction
                          int grid[3]){           // grid size (unit cells)

            for(int d = 0; d < 3; d++){
               if(cs::pbc[d]){
                  cells_unpadded[d] = cs::total_num_unit_cells[d];
                  grid[d] = cells_unpadded[d];
               }
               else{
                  cells_unpadded[d] = int(cmax[d] - cmin[d] + 1);
                  grid[d] = fast_fft_size(2*cells_unpadded[d] - 1);
               }
            }

            Nx = grid[0];
            Ny = grid[1];
            Nz = grid[2];
            Nz_padded = 2*(Nz/2+1);

            return;

         }

         //------------------------------------------------------------------------------
         // Grid point of each atom, the process holding it and the offsets of the atom in
         // that process's moment and field arrays, then set up the exchange between the
         // atoms and their grid points
         //------------------------------------------------------------------------------
         void map_atoms_to_grid(const std::vector<int>& atom_site,     // site of each atom (-1 if none)
                                const std::vector<int64_t>& atom_cell, // unit cell of each atom
                                const std::vector<int>& field_site,    // field site of each unit cell site
                                const int64_t cmin[3],                 // first unit cell holding atoms
                                const int cells_unpadded[3]){          // number of unit cells along each direction

            const int num_local_atoms = atom_site.size();
            const int m_stride = 3*num_sites;                      // moment values per grid point
            const int h_stride = 3*(num_sites + num_sensor_sites); // field values per grid point

            std::vector<int> atom_process(num_local_atoms, -1);
            std::vector<int64_t> atom_m_offset(num_local_atoms, -1);
            std::vector<int64_t> atom_h_offset(num_local_atoms, -1);

            for(int atom = 0; atom < num_local_atoms; atom++){

               const int u = atom_site[atom];
               if(u < 0) continue;

               // unit cell on the grid
               int64_t c[3];
               for(int d = 0; d < 3; d++){
                  c[d] = atom_cell[3*atom+d];
                  if(cs::pbc[d]){
                     // wrap into the periodic system
                     c[d] = c[d] % cells_unpadded[d];
                     if(c[d] < 0) c[d] += cells_unpadded[d];
                  }
                  else c[d] -= cmin[d];
               }

               // process holding the grid point and the position of the point in its slab
               int process;
               int64_t x_local;
               grid_point_process(c[0], process, x_local);
               const int64_t point = c[2] + int64_t(Nz_padded) * (c[1] + int64_t(Ny) * x_local);

               const bool magnetic = mp::material[atoms::type_array[atom]].non_magnetic == 0;
               atom_process[atom] = process;
               if(magnetic) atom_m_offset[atom] = point*m_stride + 3*field_site[u];
               atom_h_offset[atom] = point*h_stride + 3*field_site[u];

            }

            setup_exchange(atom_process, atom_m_offset, atom_h_offset);

            // every (grid point, field site) of this process's slab holds at most one atom
            std::string error;
            std::vector<char> occupied(num_local_real*(num_sites + num_sensor_sites), 0);
            for(size_t i = 0; i < recv_h_offset.size(); i++){
               const int64_t site_in_grid = recv_h_offset[i] / 3;
               if(occupied[site_in_grid]){
                  error = "Error - dipole:solver = atomistic-fft found two atoms on the same lattice site. "
                          "Use another dipole solver for this system.";
               }
               occupied[site_in_grid] = 1;
            }
            stop_on_error(error);

            return;

         }

         //------------------------------------------------------------------------------
         // Allocate the moment, field and tensor arrays and plan the transforms of the
         // moments and fields (all sites and components at once, interleaved)
         //------------------------------------------------------------------------------
         void allocate_arrays(){

            const int m_stride = 3*num_sites;                      // moment values per grid point
            const int h_stride = 3*(num_sites + num_sensor_sites); // field values per grid point
            const int k_stride = 6*num_pairs;                      // source tensor values per grid point
            const int s_stride = 6*num_sensor_sites*num_sites;     // sensor tensor values per grid point

            // Calculate memory requirements and inform user
            const double m_size = double(local_complex_size(m_stride));
            const double h_size = double(local_complex_size(h_stride));
            const double k_size = double(local_complex_size(k_stride));
            const double s_size = (num_sensor_sites > 0) ? double(local_complex_size(s_stride)) : 0.0;
            const double mem_local = ( 2.0*(m_size + h_size)*sizeof(double)    // M_r, H_r
                                     + (m_size + h_size)*sizeof(fftw_complex) // M_k, H_k
                                     + k_size*sizeof(fftw_complex)            // K_k
                                     + s_size*sizeof(fftw_complex)            // S_k
                                     ) / 1.0e6;
            const double mem = max_over_processes(mem_local);
            const std::string per_process = (vmpi::num_processors > 1) ? " (largest process)" : "";
            zlog << zTs() << "Atomistic FFT dipole field calculation has been enabled and requires " << mem
                 << " MB of RAM" << per_process << std::endl;
            std::cout     << "Atomistic FFT dipole field calculation has been enabled and requires " << mem
                          << " MB of RAM" << per_process << std::endl;
            zlog << zTs() << "Atomistic FFT dipole grid: " << Nx << " x " << Ny << " x " << Nz << " unit cells, "
                 << num_sites << " magnetic sites (" << num_pairs << " site pairs), " << num_sensor_sites
                 << " sensor sites" << std::endl;

            M_r = fftw_alloc_real(2*local_complex_size(m_stride));
            H_r = fftw_alloc_real(2*local_complex_size(h_stride));
            M_k = fftw_alloc_complex(local_complex_size(m_stride));
            H_k = fftw_alloc_complex(local_complex_size(h_stride));
            K_k = fftw_alloc_complex(local_complex_size(k_stride));
            S_k = nullptr;
            if(num_sensor_sites > 0) S_k = fftw_alloc_complex(local_complex_size(s_stride));
            if(M_r == nullptr || H_r == nullptr || M_k == nullptr || H_k == nullptr || K_k == nullptr ||
               (num_sensor_sites > 0 && S_k == nullptr)){
               err::fatal("Error - not enough memory for the atomistic FFT dipole solver");
            }

            // FFTW_MEASURE times several algorithms and keeps the fastest, so the fields can differ in the
            // last bits from run to run; the reproducible test builds (make serial-test, parallel-test) define
            // FFTW_ESTIMATE_PLANS and use FFTW_ESTIMATE, which always picks the same algorithm
            #ifdef FFTW_ESTIMATE_PLANS
               const unsigned plan_flags = FFTW_ESTIMATE;
            #else
               const unsigned plan_flags = FFTW_MEASURE;
            #endif

            plan_M = plan_forward(m_stride, M_r, M_k, plan_flags);
            plan_H = plan_inverse(h_stride, H_k, H_r, plan_flags);
            if(plan_M == nullptr || plan_H == nullptr){
               err::fatal("Error - FFTW could not plan the transforms of the atomistic FFT dipole solver");
            }

            return;

         }

         //------------------------------------------------------------------------------
         // Tensors K_ft(R) = D(R.a + d_f - d_t) between field site f and source site t
         // for a list of site pairs, on the x planes of this process, transformed to
         // k-space (the padding of the last dimension is zero)
         //------------------------------------------------------------------------------
         void calculate_tensors(const std::vector<int>& first_site,  // field site f of each tensor, in stored order
                                const std::vector<int>& second_site, // source site t of each tensor
                                const std::vector<double>& site_pos, // position of each field site (A)
                                const double a[3],                   // unit cell size (A)
                                const int grid[3],                   // grid size (unit cells)
                                const int cells_unpadded[3],         // number of unit cells along each direction
                                const double norm,                   // prefactor and FFT normalisation
                                const int64_t local_nx,              // number of x planes held by this process
                                const int64_t local_x_start,         // first x plane held by this process
                                fftw_complex* T_k){                  // k-space tensors, [k][tensor][6 components]

            const int num_tensors = first_site.size();
            const int stride = 6*num_tensors; // tensor values per grid point

            double* T_r = fftw_alloc_real(2*local_complex_size(stride));
            if(T_r == nullptr) err::fatal("Error - not enough memory for the atomistic FFT dipole solver");
            fftw_plan plan_T = plan_forward(stride, T_r, T_k, FFTW_ESTIMATE);

            for(int64_t i = 0; i < num_local_real*stride; i++) T_r[i] = 0.0;

            for(int64_t i = 0; i < local_nx; i++){
               for(int j = 0; j < Ny; j++){
                  for(int k = 0; k < Nz; k++){
                     const int idx[3] = {int(local_x_start + i), j, k};
                     const int64_t point = k + int64_t(Nz_padded) * (j + int64_t(Ny) * i);
                     for(int n = 0; n < num_tensors; n++){
                        const int f = first_site[n];
                        const int t = second_site[n];
                        const double offset[3] = { site_pos[3*f+0] - site_pos[3*t+0],
                                                   site_pos[3*f+1] - site_pos[3*t+1],
                                                   site_pos[3*f+2] - site_pos[3*t+2] };
                        dipole_tensor(idx, offset, a, grid, cells_unpadded, norm, &T_r[point*stride + 6*n]);
                     }
                  }
               }
            }

            fftw_execute(plan_T);
            fftw_destroy_plan(plan_T);
            fftw_free(T_r);

            return;

         }

         //------------------------------------------------------------------------------
         // Free the moment, field and tensor arrays and the plans of the transforms (once
         // only: the GPU version frees them after copying the tensors to the device)
         //------------------------------------------------------------------------------
         void free_transform_arrays(){

            if(M_r == nullptr) return;

            fftw_destroy_plan(plan_M);
            fftw_destroy_plan(plan_H);

            fftw_free(M_r);
            fftw_free(M_k);
            fftw_free(H_r);
            fftw_free(H_k);
            fftw_free(K_k);
            if(S_k != nullptr) fftw_free(S_k);

            M_r = nullptr;
            M_k = nullptr;
            H_r = nullptr;
            H_k = nullptr;
            K_k = nullptr;
            S_k = nullptr;

            return;

         }

         #endif

         //-----------------------------------------------------------------------------
         // Function to initialise dipole field calculation using FFT solver
         //-----------------------------------------------------------------------------
         void initialize_atomistic_fft_solver(){

            #ifdef FFT

            initialize_fftw();

            // unit cell size and fractional site positions
            const double a[3] = { cs::unit_cell.dimensions[0],
                                  cs::unit_cell.dimensions[1],
                                  cs::unit_cell.dimensions[2] };
            const int num_uc_sites = cs::unit_cell.atom.size();
            std::vector<double> frac(3*num_uc_sites);
            for(int u = 0; u < num_uc_sites; u++){
               frac[3*u+0] = cs::unit_cell.atom[u].x;
               frac[3*u+1] = cs::unit_cell.atom[u].y;
               frac[3*u+2] = cs::unit_cell.atom[u].z;
            }

            // unit cell site and unit cell of each atom
            std::vector<int> atom_site;
            std::vector<int64_t> atom_cell;
            std::vector<int> magnetic_atoms_on_site, sensor_atoms_on_site;
            int64_t cmin[3], cmax[3];
            find_atom_sites(a, frac, atom_site, atom_cell, magnetic_atoms_on_site, sensor_atoms_on_site, cmin, cmax);

            // field sites: source sites, then sensor sites
            std::vector<int> field_site;
            number_field_sites(magnetic_atoms_on_site, sensor_atoms_on_site, field_site);
            const int num_field_sites = num_sites + num_sensor_sites;

            // grid of unit cells
            int cells_unpadded[3];
            int grid[3];
            choose_grid(cmin, cmax, cells_unpadded, grid);

            // slab of x planes held by this process
            int64_t local_nx, local_x_start;
            slab_decomposition(local_nx, local_x_start);
            num_local_real = local_nx * int64_t(Ny) * int64_t(Nz_padded);

            // grid point of each atom and the exchange of moments and fields
            map_atoms_to_grid(atom_site, atom_cell, field_site, cmin, cells_unpadded);

            allocate_arrays();

            // positions of the field sites (A)
            std::vector<double> site_pos(3*num_field_sites);
            for(int u = 0; u < num_uc_sites; u++){
               if(field_site[u] < 0) continue;
               for(int d = 0; d < 3; d++) site_pos[3*field_site[u]+d] = frac[3*u+d]*a[d];
            }

            // FFTW does not normalise the transforms, so normalise here
            const double norm = constants::dipole_prefactor / (double(Nx)*double(Ny)*double(Nz));

            // source tensors K_st, s <= t, in the order of pair_index
            std::vector<int> first_site, second_site;
            for(int s = 0; s < num_sites; s++){
               for(int t = s; t < num_sites; t++){
                  first_site.push_back(s);
                  second_site.push_back(t);
               }
            }
            calculate_tensors(first_site, second_site, site_pos, a, grid, cells_unpadded, norm,
                              local_nx, local_x_start, K_k);

            // sensor tensors K_rt for every sensor site r and source site t
            if(num_sensor_sites > 0){
               first_site.clear();
               second_site.clear();
               for(int r = 0; r < num_sensor_sites; r++){
                  for(int t = 0; t < num_sites; t++){
                     first_site.push_back(num_sites + r);
                     second_site.push_back(t);
                  }
               }
               calculate_tensors(first_site, second_site, site_pos, a, grid, cells_unpadded, norm,
                                 local_nx, local_x_start, S_k);
            }

            initialised = true;

            #endif

            return;

         }

         //-----------------------------------------------------------------------------
         // Function to update the dipole field with the FFT solver
         //-----------------------------------------------------------------------------
         void update_field_atomistic_fft(const std::vector<double>& x_spin_array, // atomic spin directions
                                         const std::vector<double>& y_spin_array,
                                         const std::vector<double>& z_spin_array){

            #ifdef FFT

            if(!initialised || M_r == nullptr){
               err::fatal("Programmer error - FFT dipole has been called but not initialised (or its arrays are on the GPU).");
            }

            // time the field update
            vutil::vtimer_t timer;
            timer.start();

            const int m_stride = 3*num_sites;                      // moment values per grid point
            const int h_stride = 3*(num_sites + num_sensor_sites); // field values per grid point
            const int k_stride = 6*num_pairs;                      // source tensor values per wave vector
            const int s_stride = 6*num_sensor_sites*num_sites;     // sensor tensor values per wave vector

            // send the moments of this process's atoms to the processes holding their grid points
            for(size_t i = 0; i < send_atoms.size(); i++){
               const int atom = send_atoms[i];
               const double mu = atom_moment[atom];
               send_buffer[3*i]     = x_spin_array[atom]*mu;
               send_buffer[3*i + 1] = y_spin_array[atom]*mu;
               send_buffer[3*i + 2] = z_spin_array[atom]*mu;
            }
            exchange_moments();

            // moments on the grid (zero where there is no magnetic atom)
            for(int64_t i = 0; i < num_local_real*m_stride; i++) M_r[i] = 0.0;
            for(size_t i = 0; i < recv_m_offset.size(); i++){
               const int64_t m_idx = recv_m_offset[i];
               if(m_idx < 0) continue; // sensor atom
               M_r[m_idx]     = recv_buffer[3*i];
               M_r[m_idx + 1] = recv_buffer[3*i + 1];
               M_r[m_idx + 2] = recv_buffer[3*i + 2];
            }

            // Forward FFT to get M_k
            fftw_execute(plan_M);

            // H_s(k) = sum_t K_st(k) . M_t(k) for source sites, with K_st = conj(K_ts) for s > t, and
            // H_r(k) = sum_t K_rt(k) . M_t(k) for sensor sites. Each H_k value is summed here and then
            // assigned (the inverse transform overwrites H_k).
            for(int64_t p = 0; p < num_local_k; p++){
               const fftw_complex* M = &M_k[p*m_stride];
               const fftw_complex* K = &K_k[p*k_stride];
               fftw_complex* H = &H_k[p*h_stride];
               for(int s = 0; s < num_sites; s++){
                  for(int b = 0; b < 3; b++){
                     double h_re = 0.0;
                     double h_im = 0.0;
                     for(int t = 0; t < num_sites; t++){
                        const double sign = (s > t) ? -1.0 : 1.0; // complex conjugate for s > t
                        const fftw_complex* Kst = &K[6*pair_index[s*num_sites + t]];
                        for(int c = 0; c < 3; c++){
                           const double k_re = Kst[tensor_component[b][c]][0];
                           const double k_im = sign * Kst[tensor_component[b][c]][1];
                           const double m_re = M[3*t + c][0];
                           const double m_im = M[3*t + c][1];
                           h_re += k_re * m_re - k_im * m_im;
                           h_im += k_re * m_im + k_im * m_re;
                        }
                     }
                     H[3*s + b][0] = h_re;
                     H[3*s + b][1] = h_im;
                  }
               }
               for(int r = 0; r < num_sensor_sites; r++){
                  const fftw_complex* S = &S_k[p*s_stride + 6*r*num_sites];
                  for(int b = 0; b < 3; b++){
                     double h_re = 0.0;
                     double h_im = 0.0;
                     for(int t = 0; t < num_sites; t++){
                        const fftw_complex* Krt = &S[6*t];
                        for(int c = 0; c < 3; c++){
                           const double k_re = Krt[tensor_component[b][c]][0];
                           const double k_im = Krt[tensor_component[b][c]][1];
                           const double m_re = M[3*t + c][0];
                           const double m_im = M[3*t + c][1];
                           h_re += k_re * m_re - k_im * m_im;
                           h_im += k_re * m_im + k_im * m_re;
                        }
                     }
                     H[3*(num_sites + r) + b][0] = h_re;
                     H[3*(num_sites + r) + b][1] = h_im;
                  }
               }
            }

            // Inverse FFT to get H in real space
            fftw_execute(plan_H);

            // send the fields back to the processes of the atoms
            for(size_t i = 0; i < recv_h_offset.size(); i++){
               const int64_t h_idx = recv_h_offset[i];
               recv_buffer[3*i]     = H_r[h_idx];
               recv_buffer[3*i + 1] = H_r[h_idx + 1];
               recv_buffer[3*i + 2] = H_r[h_idx + 2];
            }
            exchange_fields();

            // save total dipole field B to the atomic field array, adding the self term
            // (2/3) mu_0 mu_i / V_atom of the atom's own moment (as the atomistic solver), and the
            // demagnetising field mu_0 H = B - mu_0 mu_i / V_atom for the magnetostatic energy. Atoms
            // without a calculated field (non-magnetic atoms without dipole:non-magnetic-sensors) get zero.
            const double prefactor = constants::dipole_prefactor; // mu_0 muB / (4 pi Ang^3)
            const double self_factor  = prefactor * 8.0 * M_PI / (3.0 * cells::atomic_volume);
            const double demag_factor = prefactor * 4.0 * M_PI / cells::atomic_volume;
            for(int atom = 0; atom < vmpi::num_local_atoms; atom++){
               const int i = atom_send_index[atom];
               const double mu = atom_moment[atom];
               const double hx = (i < 0) ? 0.0 : send_buffer[3*i];
               const double hy = (i < 0) ? 0.0 : send_buffer[3*i + 1];
               const double hz = (i < 0) ? 0.0 : send_buffer[3*i + 2];
               const double bx = hx + self_factor * x_spin_array[atom] * mu;
               const double by = hy + self_factor * y_spin_array[atom] * mu;
               const double bz = hz + self_factor * z_spin_array[atom] * mu;
               dipole::atom_dipolar_field_array_x[atom] = bx;
               dipole::atom_dipolar_field_array_y[atom] = by;
               dipole::atom_dipolar_field_array_z[atom] = bz;
               dipole::atom_mu0demag_field_array_x[atom] = bx - demag_factor * x_spin_array[atom] * mu;
               dipole::atom_mu0demag_field_array_y[atom] = by - demag_factor * y_spin_array[atom] * mu;
               dipole::atom_mu0demag_field_array_z[atom] = bz - demag_factor * z_spin_array[atom] * mu;
            }

            timer.stop();

            total_time += timer.elapsed_time();
            count++;

            #endif

            return;

         }

         //-----------------------------------------------------------------------------
         // Function to finalize FFT solver and release memory
         //-----------------------------------------------------------------------------
         void finalize_atomistic_fft_solver(){

            #ifdef FFT

            if(!initialised) return;

            // average time of a field update (the largest over the processes in parallel)
            if(count > 0){
               const double average_time = max_over_processes(total_time / double(count));
               if(vmpi::my_rank == 0){
                  std::cout << "Average atomistic FFT dipole field update time = " << average_time << " s ("
                            << count << " updates)" << std::endl;
               }
               zlog << zTs() << "Average atomistic FFT dipole field update time = " << average_time << " s ("
                    << count << " updates)" << std::endl;
            }

            zlog << zTs() << "Deallocating memory for atomistic FFT dipole calculation" << std::endl;

            free_transform_arrays();

            finalize_fftw();

            initialised = false;

            #endif

            return;

         }

      } // end of namespace atomistic_fft

   } // end of namespace internal

   //------------------------------------------------------------------------------
   // True for dipole:solver = atomistic-fft
   //------------------------------------------------------------------------------
   bool atomistic_fft_solver(){
      return dipole::activated && dipole::internal::solver == dipole::internal::atomisticfft;
   }

   //------------------------------------------------------------------------------
   // Data of the atomistic FFT solver for the GPU version: the grid, the place of each
   // atom on it and the k-space tensors (serial only, as the GPU version runs on one
   // process). Returns false if the solver is not set up.
   //------------------------------------------------------------------------------
   bool get_atomistic_fft_data(atomistic_fft_data_t& data){

      #ifdef FFT

      namespace fa = dipole::internal::atomistic_fft;
      if(!fa::initialised || fa::K_k == nullptr) return false;

      data.Nx = fa::Nx;
      data.Ny = fa::Ny;
      data.Nz = fa::Nz;
      data.Nz_padded = fa::Nz_padded;
      data.num_sites = fa::num_sites;
      data.num_sensor_sites = fa::num_sensor_sites;
      data.num_pairs = fa::num_pairs;
      data.num_k = fa::num_local_k;
      data.pair_index = fa::pair_index.data();
      data.K_k = &fa::K_k[0][0];
      data.S_k = (fa::S_k != nullptr) ? &fa::S_k[0][0] : nullptr;

      // offsets of each atom's moment and field in the real space grids (in serial the atoms
      // received are the atoms sent, in the same order)
      const int num_atoms = vmpi::num_local_atoms;
      data.atom_m_offset.assign(num_atoms, -1);
      data.atom_h_offset.assign(num_atoms, -1);
      data.atom_moment.assign(num_atoms, 0.0);
      for(int atom = 0; atom < num_atoms; atom++){
         data.atom_moment[atom] = fa::atom_moment[atom];
         const int i = fa::atom_send_index[atom];
         if(i < 0) continue;
         data.atom_m_offset[atom] = fa::recv_m_offset[i];
         data.atom_h_offset[atom] = fa::recv_h_offset[i];
      }

      const double prefactor = constants::dipole_prefactor; // mu_0 muB / (4 pi Ang^3)
      data.self_factor  = prefactor * 8.0 * M_PI / (3.0 * cells::atomic_volume);
      data.demag_factor = prefactor * 4.0 * M_PI / cells::atomic_volume;

      return true;

      #else

      return false;

      #endif

   }

   //------------------------------------------------------------------------------
   // Free the CPU transform arrays of the atomistic FFT solver once the GPU version
   // holds the tensors (the CPU solver can then no longer update the field)
   //------------------------------------------------------------------------------
   void release_atomistic_fft_host_arrays(){

      #ifdef FFT
         dipole::internal::atomistic_fft::free_transform_arrays();
      #endif

      return;

   }

} // end of namespace dipole
