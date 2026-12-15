//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Sarah Jenkins, Andrea Meo and Richard F L Evans 2017.
//   All rights reserved.
//
//------------------------------------------------------------------------------
//

// C++ standard library headers
#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <vector>

// Vampire headers
#include "atoms.hpp"
#include "cells.hpp"
#include "constants.hpp"
#include "dipole.hpp"
#include "errors.hpp"
#include "sim.hpp"
#include "vio.hpp"
#include "vmpi.hpp"
#include "vutil.hpp"

#ifdef FFT
#include <fftw3.h>
#endif

// dipole module headers
#include "internal.hpp"

namespace dipole{

   namespace internal{

      //------------------------------------------------------------------------------
      // Macrocell dipole field using a Fast Fourier Transform
      //------------------------------------------------------------------------------
      // The field of cell i is the same as for the tensor solver,
      //
      //    B_i = prefactor [ (8 pi / 3 V_i) m_i + sum_j T(r_ij) . m_j ]
      //
      // with m the cell moments (muB), V_i the magnetic volume of cell i and the
      // self term (2/3) mu_0 M. Here T is the point dipole tensor
      //
      //    T(r) = (3 r r - r^2 I) / r^5,    T(0) = 0,
      //
      // between the centres of the cells of the regular cell grid (macro-cell-size),
      // which depends only on r_ij, so the sum is a convolution and is calculated
      // with FFTs:
      //
      //    sum_j T(r_ij) . m_j = iFFT[ FFT(T) . FFT(m) ]
      //
      // In non-periodic directions the grid is doubled with zero padding, so the
      // circular convolution of the FFT equals the linear sum. In periodic directions
      // the grid is not padded and each pair interacts with its nearest image only.
      //
      // Near-field correction: as in the tensor solver, cells closer than
      // dipole:cutoff-radius (on the grid) interact through the tensor averaged over
      // all pairs of atoms in the two cells, and each cell with itself through the
      // intra-cell tensor (the mean over all pairs of different atoms in the cell).
      // The FFT sum is corrected with the difference
      //
      //    dT_ij = <T(r_b - r_a)>_{a in i, b in j} - T(r_ij)   (grid point tensor, 0 for i = j)
      //
      // held as a sparse list for the local cells, so the near field is that of the
      // tensor solver and the far field that of point dipoles at the grid points.
      // When the centre of mass of every cell lies on its grid point the field equals
      // that of the tensor solver.
      //
      // mu_0 H = B - mu_0 M of each cell uses the self term -(4 pi / 3 V_i) m_i.
      //
      // Every process calculates the grid sum for all cells from the cell moments of
      // all processes (cells::mag), corrects the fields of its own cells and sets the
      // fields of its own atoms.
      //------------------------------------------------------------------------------

      #ifdef FFT
      namespace {

         bool fft_initialised = false;

         int num_cells_x = 0; // number of cells in x, y, z (of the cells module)
         int num_cells_y = 0;
         int num_cells_z = 0;
         int period_cells[3] = {0, 0, 0}; // number of cells in one period along periodic directions
         int Nx = 0;          // FFT grid size in x, y, z (doubled in non-periodic directions)
         int Ny = 0;
         int Nz = 0;
         int num_real = 0;    // number of real space grid points, Nx Ny Nz
         int num_complex = 0; // number of k-space grid points of the real to complex transform, Nx Ny (Nz/2+1)

         double* M_r = nullptr;       // cell moments on the grid (3 interleaved components, muB)
         double* H_r = nullptr;       // sum_j T(r_ij) . m_j on the grid (3 interleaved components)
         fftw_complex* M_k = nullptr; // transformed moments
         fftw_complex* H_k = nullptr; // transformed field
         fftw_complex* T_k = nullptr; // transformed tensor (6 interleaved components xx, xy, xz, yy, yz, zz)

         fftw_plan plan_M;
         fftw_plan plan_H;

         std::vector<int> grid_index; // grid point of each cell

         // near-field correction (compressed rows, one for each local cell)
         std::vector<int> near_row_cell;     // cell of each row
         std::vector<int> near_row_start;    // first entry of each row (size number of rows + 1)
         std::vector<int> near_cell;         // grid point of the near cell j of each entry
         std::vector<double> near_tensor;    // dT_ij of each entry (6 components xx, xy, xz, yy, yz, zz, 1/A^3)

         //--------------------------------------------------------------------------
         // Mean dipole tensor over all pairs of atoms a in cell i and b in cell j,
         // with the atoms of cell j displaced by (sx, sy, sz) (periodic image), or for
         // i = j over all pairs of different atoms (divided by the square of the
         // number of atoms, as in the tensor solver)
         //--------------------------------------------------------------------------
         void mean_atom_pair_tensor(const std::vector<double>& atoms_i, // positions and moments of the atoms of cell i (4 per atom)
                                    const std::vector<double>& atoms_j, // and of cell j
                                    const bool same_cell,
                                    const double sx, const double sy, const double sz,
                                    double t[6]){

            for(int c = 0; c < 6; c++) t[c] = 0.0;

            const int num_i = atoms_i.size()/4;
            const int num_j = atoms_j.size()/4;

            for(int a = 0; a < num_i; a++){
               const double xa = atoms_i[4*a+0] - sx;
               const double ya = atoms_i[4*a+1] - sy;
               const double za = atoms_i[4*a+2] - sz;
               for(int b = 0; b < num_j; b++){
                  if(same_cell && a == b) continue;
                  const double rx = atoms_j[4*b+0] - xa;
                  const double ry = atoms_j[4*b+1] - ya;
                  const double rz = atoms_j[4*b+2] - za;
                  const double r2 = rx*rx + ry*ry + rz*rz;
                  const double ir = 1.0/sqrt(r2);
                  const double ir5 = ir*ir*ir/r2;
                  t[0] += (3.0*rx*rx - r2)*ir5;
                  t[1] += (3.0*rx*ry     )*ir5;
                  t[2] += (3.0*rx*rz     )*ir5;
                  t[3] += (3.0*ry*ry - r2)*ir5;
                  t[4] += (3.0*ry*rz     )*ir5;
                  t[5] += (3.0*rz*rz - r2)*ir5;
               }
            }

            const double inorm = 1.0/(double(num_i)*double(num_j));
            for(int c = 0; c < 6; c++) t[c] *= inorm;

            return;

         }

         //--------------------------------------------------------------------------
         // Cell at grid offset d from cell celli, or -1 if it lies outside the system
         // (non-periodic directions); shift is the displacement (Angstroms) of the
         // periodic image of that cell at the offset from the cell itself
         //--------------------------------------------------------------------------
         int offset_cell(const int celli, const int d[3], const double cs[3], double shift[3]){
            const int n[3] = {cs::pbc[0] ? period_cells[0] : num_cells_x,
                              cs::pbc[1] ? period_cells[1] : num_cells_y,
                              cs::pbc[2] ? period_cells[2] : num_cells_z};
            const int ijk_i[3] = {celli/(num_cells_y*num_cells_z), (celli/num_cells_z) % num_cells_y, celli % num_cells_z};
            int ijk[3];
            for(int c = 0; c < 3; c++){
               int g = ijk_i[c] + d[c];
               shift[c] = 0.0;
               if(g < 0 || g >= n[c]){
                  if(!cs::pbc[c]) return -1;
                  const int wrapped = ((g % n[c]) + n[c]) % n[c];
                  shift[c] = double(g - wrapped)*cs[c];
                  g = wrapped;
               }
               ijk[c] = g;
            }
            return (ijk[0]*num_cells_y + ijk[1])*num_cells_z + ijk[2];
         }

      }
      #endif

      //-----------------------------------------------------------------------------
      // Function to initialise the macrocell FFT dipole solver
      //-----------------------------------------------------------------------------
      void initialize_fft_solver(const int num_local_cells,                                 // number of cells with atoms on this process
                                 const std::vector<int>& local_cell_array,                    // their cell IDs
                                 const std::vector<int>& num_atoms_in_cell,                   // number of atoms in each cell (this process)
                                 const std::vector<int>& num_atoms_in_cell_global,            // number of atoms in each cell (all processes)
                                 const std::vector < std::vector <int> >& index_atoms_array,  // atoms of each cell (this process)
                                 const std::vector<double>& atom_coords_x,                    // atomic coordinates (Angstroms)
                                 const std::vector<double>& atom_coords_y,
                                 const std::vector<double>& atom_coords_z){

         #ifdef FFT

            // cell size (Angstroms)
            const double cs[3] = {cells::macro_cell_size_x, cells::macro_cell_size_y, cells::macro_cell_size_z};

            // number of cells in x, y and z, as in cells::initialize; cells are numbered (i ny + j) nz + k
            num_cells_x = static_cast<int>(ceil((cs::system_dimensions[0]+0.01)/cs[0]));
            num_cells_y = static_cast<int>(ceil((cs::system_dimensions[1]+0.01)/cs[1]));
            num_cells_z = static_cast<int>(ceil((cs::system_dimensions[2]+0.01)/cs[2]));

            if(num_cells_x*num_cells_y*num_cells_z != cells::num_cells){
               std::ostringstream message;
               message << "Programmer error - the FFT dipole solver grid of " << num_cells_x << " x " << num_cells_y << " x " << num_cells_z
                       << " cells does not match the " << cells::num_cells << " cells of the cells module.";
               err::fatal(message.str());
            }

            // along periodic directions the grid must tile one period (the system size) exactly; the cells module
            // adds a cell beyond it, which holds no atoms
            const char axis[3] = {'x', 'y', 'z'};
            for(int d = 0; d < 3; d++){
               if(!cs::pbc[d]) continue;
               const double ratio = cs::system_dimensions[d]/cs[d];
               period_cells[d] = static_cast<int>(round(ratio));
               if(period_cells[d] < 1 || std::abs(ratio - double(period_cells[d])) > 1.0e-6*ratio){
                  const int n = std::max(1, period_cells[d]);
                  std::ostringstream message;
                  message << "Error - the fft dipole solver with periodic boundaries along " << axis[d] << " needs a macro-cell size that "
                          << "divides the system size along " << axis[d] << " (" << cs::system_dimensions[d] << " A, a whole number of unit cells), "
                          << "so that the cells tile one period: " << ratio << " cells of " << cs[d] << " A were found. "
                          << "Set cells:macro-cell-size to " << cs::system_dimensions[d]/double(n) << " A (" << n << " cells) or change the system size.";
                  err::fatal(message.str());
               }
            }

            // pad non-periodic directions so that the circular convolution equals the linear sum
            Nx = cs::pbc[0] ? period_cells[0] : 2*num_cells_x;
            Ny = cs::pbc[1] ? period_cells[1] : 2*num_cells_y;
            Nz = cs::pbc[2] ? period_cells[2] : 2*num_cells_z;

            num_real    = Nx*Ny*Nz;
            num_complex = Nx*Ny*(Nz/2+1);

            // allocate arrays
            M_r = (double*) fftw_malloc(sizeof(double) * 3 * num_real);
            H_r = (double*) fftw_malloc(sizeof(double) * 3 * num_real);
            M_k = (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * 3 * num_complex);
            H_k = (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * 3 * num_complex);
            T_k = (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * 6 * num_complex);
            double* T_r = (double*) fftw_malloc(sizeof(double) * 6 * num_real);

            const double mem = (double(num_real) * 12.0 * sizeof(double) + double(num_complex) * 12.0 * sizeof(fftw_complex)) / 1.0e6;
            zlog << zTs() << "Macrocell FFT dipole solver: " << num_cells_x << " x " << num_cells_y << " x " << num_cells_z << " cells, FFT grid "
                 << Nx << " x " << Ny << " x " << Nz << ", " << mem << " MB of RAM during initialisation" << std::endl;
            std::cout     << "Macrocell FFT dipole field calculation has been enabled and requires " << mem << " MB of RAM" << std::endl;

            // test builds plan with FFTW_ESTIMATE, which always picks the same algorithm, so results are reproducible
            #ifdef FFTW_ESTIMATE_PLANS
               const unsigned int plan_flags = FFTW_ESTIMATE;
            #else
               const unsigned int plan_flags = FFTW_MEASURE;
            #endif

            // plans for 3 (moments, fields) or 6 (tensor) interleaved components
            int n[3] = {Nx, Ny, Nz};
            int nk[3] = {Nx, Ny, Nz/2+1};
            plan_M = fftw_plan_many_dft_r2c(3, n, 3, M_r, n, 3, 1, M_k, nk, 3, 1, plan_flags);
            plan_H = fftw_plan_many_dft_c2r(3, n, 3, H_k, nk, 3, 1, H_r, n, 3, 1, plan_flags);
            fftw_plan plan_T = fftw_plan_many_dft_r2c(3, n, 6, T_r, n, 6, 1, T_k, nk, 6, 1, FFTW_ESTIMATE);

            // point dipole tensor between grid points, normalised by the number of grid points (FFTW does not
            // normalise the inverse transform). Along open directions the displacement of grid index i is i for
            // i <= N/2 and i - N above (the padding ensures that only displacements below the number of cells
            // occur). Along periodic directions each pair interacts with its nearest image; with an even number of
            // cells a displacement of exactly half the period has two nearest images, at +N/2 and -N/2, and takes the
            // mean of the two, so that the interaction is symmetric (T_ij = T_ji)
            const int N[3] = {Nx, Ny, Nz};
            for(int i = 0; i < Nx; i++){
               for(int j = 0; j < Ny; j++){
                  for(int k = 0; k < Nz; k++){

                     const int index = 6*(k + Nz*(j + Ny*i));
                     for(int c = 0; c < 6; c++) T_r[index + c] = 0.0;
                     if(i == 0 && j == 0 && k == 0) continue;

                     // images of the displacement along each direction (one, or two at half the period)
                     const int g[3] = {i, j, k};
                     int image[3][2];
                     int num_images[3];
                     for(int c = 0; c < 3; c++){
                        image[c][0] = (2*g[c] <= N[c]) ? g[c] : g[c] - N[c];
                        num_images[c] = 1;
                        if(cs::pbc[c] && 2*g[c] == N[c]){
                           image[c][1] = -g[c];
                           num_images[c] = 2;
                        }
                     }
                     const double weight = 1.0/double(num_images[0]*num_images[1]*num_images[2]*num_real);

                     for(int a = 0; a < num_images[0]; a++){
                        for(int b = 0; b < num_images[1]; b++){
                           for(int e = 0; e < num_images[2]; e++){
                              const double rx = cs[0]*double(image[0][a]);
                              const double ry = cs[1]*double(image[1][b]);
                              const double rz = cs[2]*double(image[2][e]);
                              const double r2 = rx*rx + ry*ry + rz*rz;
                              const double r = sqrt(r2);
                              const double ir5 = weight/(r2*r2*r);
                              T_r[index + 0] += (3.0*rx*rx - r2)*ir5;
                              T_r[index + 1] += (3.0*rx*ry     )*ir5;
                              T_r[index + 2] += (3.0*rx*rz     )*ir5;
                              T_r[index + 3] += (3.0*ry*ry - r2)*ir5;
                              T_r[index + 4] += (3.0*ry*rz     )*ir5;
                              T_r[index + 5] += (3.0*rz*rz - r2)*ir5;
                           }
                        }
                     }

                  }
               }
            }

            fftw_execute(plan_T);
            fftw_destroy_plan(plan_T);
            fftw_free(T_r);

            // grid point of each cell (-1 for the cells beyond one period, which hold no atoms)
            grid_index.resize(cells::num_cells);
            for(int cell = 0; cell < cells::num_cells; cell++){
               const int i = cell/(num_cells_y*num_cells_z);
               const int j = (cell/num_cells_z) % num_cells_y;
               const int k = cell % num_cells_z;
               if((cs::pbc[0] && i >= period_cells[0]) || (cs::pbc[1] && j >= period_cells[1]) || (cs::pbc[2] && k >= period_cells[2])){
                  if(num_atoms_in_cell_global[cell] > 0){
                     err::fatal("Programmer error - a macro-cell beyond the periodic system holds atoms in the fft dipole solver.");
                  }
                  grid_index[cell] = -1;
                  continue;
               }
               grid_index[cell] = k + Nz*(j + Ny*i);
            }

            //------------------------------------------------------------------------
            // near-field correction
            //------------------------------------------------------------------------
            vutil::vtimer_t timer;
            timer.start();
            std::cout << "Calculating near-field corrections for the FFT dipole solver" << std::flush;

            // cell offsets within the cutoff (in cells along each direction)
            const double cutoff = dipole::cutoff * cells::macro_cell_size * (1.0 + 1.0e-6);
            const int num_cells_xyz[3] = {num_cells_x, num_cells_y, num_cells_z};
            int max_offset[3];
            for(int d = 0; d < 3; d++){
               max_offset[d] = static_cast<int>(floor(cutoff/cs[d]));
               // without periodic images an offset cannot reach beyond the system
               if(!cs::pbc[d] && max_offset[d] > num_cells_xyz[d]-1) max_offset[d] = num_cells_xyz[d]-1;
            }

            // offsets (dx, dy, dz) within the cutoff, keeping along periodic directions only the nearest image, as the
            // grid tensor, so that no pair of cells is counted twice; the two images at half the period each have
            // weight 1/2
            std::vector<int> offsets(0);
            std::vector<double> offset_weight(0);
            for(int dx = -max_offset[0]; dx <= max_offset[0]; dx++){
               for(int dy = -max_offset[1]; dy <= max_offset[1]; dy++){
                  for(int dz = -max_offset[2]; dz <= max_offset[2]; dz++){
                     const double rx = dx*cs[0];
                     const double ry = dy*cs[1];
                     const double rz = dz*cs[2];
                     if(rx*rx + ry*ry + rz*rz > cutoff*cutoff) continue;
                     const int d[3] = {dx, dy, dz};
                     bool nearest_image = true;
                     double weight = 1.0;
                     for(int c = 0; c < 3; c++){
                        if(!cs::pbc[c]) continue;
                        if(2*d[c] > N[c] || 2*d[c] < -N[c]) nearest_image = false;
                        else if(2*d[c] == N[c] || 2*d[c] == -N[c]) weight *= 0.5;
                     }
                     if(!nearest_image) continue;
                     offsets.push_back(dx);
                     offsets.push_back(dy);
                     offsets.push_back(dz);
                     offset_weight.push_back(weight);
                  }
               }
            }
            const int num_offsets = offsets.size()/3;

            // cells whose atoms are needed: the local cells and the cells with atoms within the cutoff of them
            std::vector<bool> need_cell(cells::num_cells, false);
            for(int lc = 0; lc < num_local_cells; lc++){
               const int celli = local_cell_array[lc];
               need_cell[celli] = true;
               for(int o = 0; o < num_offsets; o++){
                  double sh[3];
                  const int cellj = offset_cell(celli, &offsets[3*o], cs, sh);
                  if(cellj >= 0) need_cell[cellj] = true;
               }
            }

            // positions of the atoms of all needed cells (from all processes in parallel)
            std::vector<int> list_of_cells_i_need(0);
            for(int cell = 0; cell < cells::num_cells; cell++){
               if(need_cell[cell] && num_atoms_in_cell_global[cell] > 0) list_of_cells_i_need.push_back(cell);
            }
            std::vector<int> list_of_cells_with_atoms(0);
            std::vector< std::vector<double> > atoms_in_cells_array(0);
            gather_atomistic_cell_data(cells::num_cells, num_local_cells, num_atoms_in_cell, local_cell_array, num_atoms_in_cell_global,
                                       index_atoms_array, atom_coords_x, atom_coords_y, atom_coords_z, atoms::m_spin_array,
                                       list_of_cells_i_need, list_of_cells_with_atoms, atoms_in_cells_array);
            std::vector<int> atoms_index(cells::num_cells, -1); // index of each cell in atoms_in_cells_array
            for(size_t i = 0; i < list_of_cells_with_atoms.size(); i++) atoms_index[list_of_cells_with_atoms[i]] = i;

            // correction tensors
            near_row_cell.resize(0);
            near_row_start.assign(1, 0);
            near_cell.resize(0);
            near_tensor.resize(0);
            for(int lc = 0; lc < num_local_cells; lc++){
               const int celli = local_cell_array[lc];
               if(atoms_index[celli] < 0) continue;
               const std::vector<double>& atoms_i = atoms_in_cells_array[atoms_index[celli]];
               for(int o = 0; o < num_offsets; o++){
                  double sh[3];
                  const int cellj = offset_cell(celli, &offsets[3*o], cs, sh);
                  if(cellj < 0 || num_atoms_in_cell_global[cellj] == 0) continue;
                  const std::vector<double>& atoms_j = atoms_in_cells_array[atoms_index[cellj]];
                  const bool same_cell = (offsets[3*o+0] == 0 && offsets[3*o+1] == 0 && offsets[3*o+2] == 0);
                  double t[6];
                  mean_atom_pair_tensor(atoms_i, atoms_j, same_cell, sh[0], sh[1], sh[2], t);
                  // subtract the grid point tensor
                  if(!same_cell){
                     const double rx = offsets[3*o+0]*cs[0];
                     const double ry = offsets[3*o+1]*cs[1];
                     const double rz = offsets[3*o+2]*cs[2];
                     const double r2 = rx*rx + ry*ry + rz*rz;
                     const double ir = 1.0/sqrt(r2);
                     const double ir5 = ir*ir*ir/r2;
                     t[0] -= (3.0*rx*rx - r2)*ir5;
                     t[1] -= (3.0*rx*ry     )*ir5;
                     t[2] -= (3.0*rx*rz     )*ir5;
                     t[3] -= (3.0*ry*ry - r2)*ir5;
                     t[4] -= (3.0*ry*rz     )*ir5;
                     t[5] -= (3.0*rz*rz - r2)*ir5;
                  }
                  near_cell.push_back(grid_index[cellj]);
                  for(int c = 0; c < 6; c++) near_tensor.push_back(offset_weight[o]*t[c]);
               }
               near_row_cell.push_back(celli);
               near_row_start.push_back(near_cell.size());
            }

            timer.stop();
            std::cout << " done! [ " << timer.elapsed_time() << " s ]" << std::endl;
            zlog << zTs() << "Macrocell FFT dipole solver: near-field corrections for " << near_row_cell.size() << " cells and "
                 << num_offsets << " cell offsets within the cutoff, " << near_cell.size() << " cell pairs, calculated in "
                 << timer.elapsed_time() << " s" << std::endl;

            // cell field arrays (all cells)
            dipole::cells_field_array_x.assign(cells::num_cells, 0.0);
            dipole::cells_field_array_y.assign(cells::num_cells, 0.0);
            dipole::cells_field_array_z.assign(cells::num_cells, 0.0);
            dipole::cells_mu0Hd_field_array_x.assign(cells::num_cells, 0.0);
            dipole::cells_mu0Hd_field_array_y.assign(cells::num_cells, 0.0);
            dipole::cells_mu0Hd_field_array_z.assign(cells::num_cells, 0.0);

            fft_initialised = true;

         #endif

         return;

      }

      //-----------------------------------------------------------------------------
      // Function to update the dipole field with the macrocell FFT solver
      //-----------------------------------------------------------------------------
      void update_field_fft(){

         #ifdef FFT

            if(!fft_initialised) err::fatal("Programmer error - the FFT dipole solver has been called but not initialised.");

            // cell moments (J/T, all cells on all processes)
            cells::mag();

            // moments on the grid (muB), zero elsewhere
            for(int i = 0; i < 3*num_real; i++) M_r[i] = 0.0;
            for(int cell = 0; cell < cells::num_cells; cell++){
               if(grid_index[cell] < 0) continue;
               const int g = 3*grid_index[cell];
               M_r[g + 0] = cells::mag_array_x[cell]*constants::i_muB;
               M_r[g + 1] = cells::mag_array_y[cell]*constants::i_muB;
               M_r[g + 2] = cells::mag_array_z[cell]*constants::i_muB;
            }

            fftw_execute(plan_M);

            // H_k = T_k . M_k (T symmetric)
            for(int q = 0; q < num_complex; q++){

               const double txx_r = T_k[6*q+0][0], txx_i = T_k[6*q+0][1];
               const double txy_r = T_k[6*q+1][0], txy_i = T_k[6*q+1][1];
               const double txz_r = T_k[6*q+2][0], txz_i = T_k[6*q+2][1];
               const double tyy_r = T_k[6*q+3][0], tyy_i = T_k[6*q+3][1];
               const double tyz_r = T_k[6*q+4][0], tyz_i = T_k[6*q+4][1];
               const double tzz_r = T_k[6*q+5][0], tzz_i = T_k[6*q+5][1];

               const double mx_r = M_k[3*q+0][0], mx_i = M_k[3*q+0][1];
               const double my_r = M_k[3*q+1][0], my_i = M_k[3*q+1][1];
               const double mz_r = M_k[3*q+2][0], mz_i = M_k[3*q+2][1];

               H_k[3*q+0][0] = txx_r*mx_r - txx_i*mx_i + txy_r*my_r - txy_i*my_i + txz_r*mz_r - txz_i*mz_i;
               H_k[3*q+0][1] = txx_r*mx_i + txx_i*mx_r + txy_r*my_i + txy_i*my_r + txz_r*mz_i + txz_i*mz_r;
               H_k[3*q+1][0] = txy_r*mx_r - txy_i*mx_i + tyy_r*my_r - tyy_i*my_i + tyz_r*mz_r - tyz_i*mz_i;
               H_k[3*q+1][1] = txy_r*mx_i + txy_i*mx_r + tyy_r*my_i + tyy_i*my_r + tyz_r*mz_i + tyz_i*mz_r;
               H_k[3*q+2][0] = txz_r*mx_r - txz_i*mx_i + tyz_r*my_r - tyz_i*my_i + tzz_r*mz_r - tzz_i*mz_i;
               H_k[3*q+2][1] = txz_r*mx_i + txz_i*mx_r + tyz_r*my_i + tyz_i*my_r + tzz_r*mz_i + tzz_i*mz_r;

            }

            fftw_execute(plan_H);

            // cell fields: grid sum plus the self term of each cell with magnetic atoms (Tesla)
            const double prefactor = constants::dipole_prefactor;
            for(int cell = 0; cell < cells::num_cells; cell++){

               if(grid_index[cell] < 0) continue; // cell beyond the periodic system (no atoms, fields stay zero)

               const int g = 3*grid_index[cell];
               double self_B = 0.0;
               double self_Hd = 0.0;
               if(dipole::internal::cells_num_atoms_in_cell[cell] > 0){
                  const double eight_pi_three_volume = 8.0*M_PI/(3.0*dipole::internal::cells_volume_array[cell]);
                  self_B  = eight_pi_three_volume;
                  self_Hd = -0.5*eight_pi_three_volume;
               }

               const double mx = M_r[g + 0];
               const double my = M_r[g + 1];
               const double mz = M_r[g + 2];

               dipole::cells_field_array_x[cell] = prefactor*(H_r[g + 0] + self_B*mx);
               dipole::cells_field_array_y[cell] = prefactor*(H_r[g + 1] + self_B*my);
               dipole::cells_field_array_z[cell] = prefactor*(H_r[g + 2] + self_B*mz);

               dipole::cells_mu0Hd_field_array_x[cell] = prefactor*(H_r[g + 0] + self_Hd*mx);
               dipole::cells_mu0Hd_field_array_y[cell] = prefactor*(H_r[g + 1] + self_Hd*my);
               dipole::cells_mu0Hd_field_array_z[cell] = prefactor*(H_r[g + 2] + self_Hd*mz);

            }

            // near-field correction of the local cells
            for(size_t row = 0; row + 1 < near_row_start.size(); row++){
               double hx = 0.0;
               double hy = 0.0;
               double hz = 0.0;
               for(int e = near_row_start[row]; e < near_row_start[row+1]; e++){
                  const int g = 3*near_cell[e];
                  const double mx = M_r[g + 0];
                  const double my = M_r[g + 1];
                  const double mz = M_r[g + 2];
                  const double* t = &near_tensor[6*e];
                  hx += t[0]*mx + t[1]*my + t[2]*mz;
                  hy += t[1]*mx + t[3]*my + t[4]*mz;
                  hz += t[2]*mx + t[4]*my + t[5]*mz;
               }
               const int cell = near_row_cell[row];
               dipole::cells_field_array_x[cell] += prefactor*hx;
               dipole::cells_field_array_y[cell] += prefactor*hy;
               dipole::cells_field_array_z[cell] += prefactor*hz;
               dipole::cells_mu0Hd_field_array_x[cell] += prefactor*hx;
               dipole::cells_mu0Hd_field_array_y[cell] += prefactor*hy;
               dipole::cells_mu0Hd_field_array_z[cell] += prefactor*hz;
            }

            // copy the cell fields to the atoms and write the cell fields if requested
            dipole::internal::copy_cell_fields_to_atoms();
            dipole::output_dipole_fields();

         #endif

         return;

      }

      //-----------------------------------------------------------------------------
      // Function to release the memory of the macrocell FFT solver
      //-----------------------------------------------------------------------------
      void finalize_fft_solver(){

         #ifdef FFT
            if(!fft_initialised) return;

            fftw_destroy_plan(plan_M);
            fftw_destroy_plan(plan_H);

            fftw_free(M_r);
            fftw_free(H_r);
            fftw_free(M_k);
            fftw_free(H_k);
            fftw_free(T_k);

            near_row_cell.clear();
            near_row_start.clear();
            near_cell.clear();
            near_tensor.clear();

            fft_initialised = false;
         #endif

         return;

      }

   } // end of internal namespace

} // end of dipole namespace
