//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Matthew Ellis and Richard F L Evans 2026. All rights reserved.
//
//------------------------------------------------------------------------------
//
// Parallel version of the grid decomposition and communication of the atomistic
// FFT dipole solver (fft_atomistic.cpp). The grids are divided into slabs of x
// planes, one per process (FFTW-MPI), and so are the tensors, so that the memory
// per process falls with the number of processes. Each process sends the moments
// of its atoms to the process holding their x plane, and receives back the
// fields. Positions do not change, so which process holds each atom's grid point
// is found once at initialisation.
//
// The k-space arrays are transposed (FFTW_MPI_TRANSPOSED_OUT/IN), which saves the
// transposes back: the product is the same at every wave vector, so its order
// does not matter as long as the tensors and moments are transformed alike.
//
// The serial version is in fft_atomistic_serial.cpp.
//------------------------------------------------------------------------------

// only for the parallel build with FFTW
#if defined(FFT) && defined(MPICF)

// C++ standard library headers
#include <iostream>
#include <string>
#include <vector>

// Vampire headers
#include "atoms.hpp"
#include "errors.hpp"
#include "vio.hpp"
#include "vmpi.hpp"

#include <fftw3-mpi.h>

#ifdef FFTW_OMP
#include <omp.h>
#endif

// dipole module headers
#include "internal.hpp"

namespace dipole{

   namespace internal{

      namespace atomistic_fft{

         //---------------------------------------------------------------------------
         // Data only needed in parallel
         //---------------------------------------------------------------------------
         std::vector<int64_t> slab_start;      // first x plane held by each process
         std::vector<int>     x_plane_process; // process holding each x plane

         std::vector<int> send_counts, send_displacements; // values sent to each process at each update
         std::vector<int> recv_counts, recv_displacements; // values received from each process at each update

         //---------------------------------------------------------------------------
         // Initialise FFTW-MPI (and the FFTW threads, if enabled, which must come first)
         //---------------------------------------------------------------------------
         void initialize_fftw(){

            #ifdef FFTW_OMP
               if(fftw_init_threads() == 0) std::cout << "Error initialising threads for FFTW!" << std::endl;
               const int num_threads = omp_get_max_threads();
               if(vmpi::my_rank == 0) std::cout << "Planning FFT with Nthreads = " << num_threads << std::endl;
               fftw_plan_with_nthreads(num_threads);
            #endif

            fftw_mpi_init();

            return;

         }

         //---------------------------------------------------------------------------
         // Release the FFTW threads, if enabled
         //---------------------------------------------------------------------------
         void finalize_fftw(){

            #ifdef FFTW_OMP
               fftw_cleanup_threads();
            #endif

            return;

         }

         //---------------------------------------------------------------------------
         // Stop every process if any process found an error (message empty if not),
         // with the message of the lowest such process, so that the root process
         // prints it
         //---------------------------------------------------------------------------
         void stop_on_error(const std::string& message){

            // lowest process with an error (num_processors if none)
            int first = message.empty() ? vmpi::num_processors : vmpi::my_rank;
            MPI_Allreduce(MPI_IN_PLACE, &first, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
            if(first == vmpi::num_processors) return;

            // send its message to every process
            int length = message.size();
            MPI_Bcast(&length, 1, MPI_INT, first, MPI_COMM_WORLD);
            std::string text = message;
            text.resize(length);
            MPI_Bcast(&text[0], length, MPI_CHAR, first, MPI_COMM_WORLD);

            err::fatal(text);

         }

         //---------------------------------------------------------------------------
         // Combine the range of unit cells and the number of atoms on each site of
         // every process
         //---------------------------------------------------------------------------
         void combine_site_search(int64_t cmin[3], int64_t cmax[3], std::vector<int>& magnetic_atoms_on_site,
                                  std::vector<int>& sensor_atoms_on_site){

            const int num_uc_sites = magnetic_atoms_on_site.size();

            MPI_Allreduce(MPI_IN_PLACE, cmin, 3, MPI_INT64_T, MPI_MIN, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, cmax, 3, MPI_INT64_T, MPI_MAX, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, magnetic_atoms_on_site.data(), num_uc_sites, MPI_INT, MPI_SUM,
                          MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, sensor_atoms_on_site.data(),   num_uc_sites, MPI_INT, MPI_SUM,
                          MPI_COMM_WORLD);

            return;

         }

         //---------------------------------------------------------------------------
         // Slab of x planes of the grid held by this process (chosen by FFTW-MPI), the
         // number of wave vectors it holds, and the slabs of every process
         //---------------------------------------------------------------------------
         void slab_decomposition(int64_t& local_nx,      // number of x planes held by this process
                                 int64_t& local_x_start){ // first x plane held by this process

            // FFTW-MPI cannot plan the transforms of a grid one unit cell long along z (the
            // last dimension); one cell along x or y works. Nz is the same on every process.
            if(Nz == 1){
               err::fatal("Error - the parallel atomistic FFT dipole solver cannot be used for a system one unit cell "
                          "thick along z (FFTW-MPI cannot plan the transforms). Use the serial version of vampire, "
                          "or another dipole solver (e.g. dipole:solver = atomistic or tensor).");
            }

            const ptrdiff_t n[3] = {Nx, Ny, Nz/2+1};
            ptrdiff_t n0, start0, n1, start1;
            fftw_mpi_local_size_many_transposed(3, n, 1, FFTW_MPI_DEFAULT_BLOCK, FFTW_MPI_DEFAULT_BLOCK,
                                                MPI_COMM_WORLD, &n0, &start0, &n1, &start1);
            local_nx = n0;
            local_x_start = start0;
            num_local_k = int64_t(n1) * int64_t(Nx) * int64_t(Nz/2+1); // transposed: [y slab][x][z]

            // slabs of every process
            std::vector<int64_t> all_nx(vmpi::num_processors);
            slab_start.resize(vmpi::num_processors);
            MPI_Allgather(&local_nx,      1, MPI_INT64_T, all_nx.data(),     1, MPI_INT64_T, MPI_COMM_WORLD);
            MPI_Allgather(&local_x_start, 1, MPI_INT64_T, slab_start.data(), 1, MPI_INT64_T, MPI_COMM_WORLD);

            // process holding each x plane
            x_plane_process.assign(Nx, -1);
            for(int p = 0; p < vmpi::num_processors; p++){
               for(int64_t i = slab_start[p]; i < slab_start[p] + all_nx[p]; i++) x_plane_process[i] = p;
            }

            if(vmpi::num_processors > Nx){
               zlog << zTs() << "Warning: atomistic FFT dipole grid has " << Nx << " x planes for "
                    << vmpi::num_processors << " processes, so some processes hold no part of the grid" << std::endl;
            }

            return;

         }

         //---------------------------------------------------------------------------
         // Process holding the x plane x of the grid, and the position of the plane in
         // its slab
         //---------------------------------------------------------------------------
         void grid_point_process(const int64_t x, int& process, int64_t& x_local){

            process = x_plane_process[x];
            x_local = x - slab_start[process];

            return;

         }

         //---------------------------------------------------------------------------
         // Set up the exchange of moments and fields between the atoms of this process
         // and the processes holding their grid points: the list of atoms sent, ordered
         // by process, and the offsets in M_r and H_r of the atoms received
         //---------------------------------------------------------------------------
         void setup_exchange(const std::vector<int>& atom_process,       // process of each atom's grid point
                             const std::vector<int64_t>& atom_m_offset,  // offset of each atom in M_r (-1 if none)
                             const std::vector<int64_t>& atom_h_offset){ // offset of each atom in H_r

            const int num_processes = vmpi::num_processors;
            const int num_local_atoms = atom_process.size();

            // atoms sent to each process, in order of process, with their offsets
            send_atoms.clear();
            atom_send_index.assign(atoms::num_atoms, -1);
            std::vector<int64_t> send_m_offset, send_h_offset;
            std::vector<int> atoms_to_process(num_processes, 0);
            for(int p = 0; p < num_processes; p++){
               for(int atom = 0; atom < num_local_atoms; atom++){
                  if(atom_process[atom] != p) continue;
                  atom_send_index[atom] = send_atoms.size();
                  send_atoms.push_back(atom);
                  send_m_offset.push_back(atom_m_offset[atom]);
                  send_h_offset.push_back(atom_h_offset[atom]);
                  atoms_to_process[p]++;
               }
            }

            // number of atoms received from each process
            std::vector<int> atoms_from_process(num_processes, 0);
            MPI_Alltoall(atoms_to_process.data(), 1, MPI_INT, atoms_from_process.data(), 1, MPI_INT,
                         MPI_COMM_WORLD);
            std::vector<int> atom_send_displacements(num_processes, 0);
            std::vector<int> atom_recv_displacements(num_processes, 0);
            for(int p = 1; p < num_processes; p++){
               atom_send_displacements[p] = atom_send_displacements[p-1] + atoms_to_process[p-1];
               atom_recv_displacements[p] = atom_recv_displacements[p-1] + atoms_from_process[p-1];
            }
            const int num_recv = atom_recv_displacements[num_processes-1] + atoms_from_process[num_processes-1];

            // offsets of the atoms received
            recv_m_offset.assign(num_recv, -1);
            recv_h_offset.assign(num_recv, -1);
            MPI_Alltoallv(send_m_offset.data(), atoms_to_process.data(), atom_send_displacements.data(), MPI_INT64_T,
                          recv_m_offset.data(), atoms_from_process.data(), atom_recv_displacements.data(),
                          MPI_INT64_T, MPI_COMM_WORLD);
            MPI_Alltoallv(send_h_offset.data(), atoms_to_process.data(), atom_send_displacements.data(), MPI_INT64_T,
                          recv_h_offset.data(), atoms_from_process.data(), atom_recv_displacements.data(),
                          MPI_INT64_T, MPI_COMM_WORLD);

            // counts and displacements of the 3 values per atom exchanged at each update
            send_counts.resize(num_processes);
            recv_counts.resize(num_processes);
            send_displacements.resize(num_processes);
            recv_displacements.resize(num_processes);
            for(int p = 0; p < num_processes; p++){
               send_counts[p] = 3*atoms_to_process[p];
               recv_counts[p] = 3*atoms_from_process[p];
               send_displacements[p] = 3*atom_send_displacements[p];
               recv_displacements[p] = 3*atom_recv_displacements[p];
            }

            send_buffer.assign(3*send_atoms.size(), 0.0);
            recv_buffer.assign(3*num_recv, 0.0);

            return;

         }

         //---------------------------------------------------------------------------
         // Send the moments of this process's atoms (send_buffer) to the processes
         // holding their grid points (recv_buffer)
         //---------------------------------------------------------------------------
         void exchange_moments(){

            MPI_Alltoallv(send_buffer.data(), send_counts.data(), send_displacements.data(), MPI_DOUBLE,
                          recv_buffer.data(), recv_counts.data(), recv_displacements.data(), MPI_DOUBLE,
                          MPI_COMM_WORLD);

            return;

         }

         //---------------------------------------------------------------------------
         // Send the fields at this process's grid points (recv_buffer) back to the
         // processes of the atoms (send_buffer)
         //---------------------------------------------------------------------------
         void exchange_fields(){

            MPI_Alltoallv(recv_buffer.data(), recv_counts.data(), recv_displacements.data(), MPI_DOUBLE,
                          send_buffer.data(), send_counts.data(), send_displacements.data(), MPI_DOUBLE,
                          MPI_COMM_WORLD);

            return;

         }

         //---------------------------------------------------------------------------
         // Largest value over the processes (on every process)
         //---------------------------------------------------------------------------
         double max_over_processes(const double value){

            double max_value = value;
            MPI_Allreduce(MPI_IN_PLACE, &max_value, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

            return max_value;

         }

         //---------------------------------------------------------------------------
         // Number of complex values to allocate on this process for howmany values per
         // grid point (the real space array holds twice as many doubles)
         //---------------------------------------------------------------------------
         int64_t local_complex_size(const int howmany){

            const ptrdiff_t n[3] = {Nx, Ny, Nz/2+1};
            ptrdiff_t n0, start0, n1, start1;

            return fftw_mpi_local_size_many_transposed(3, n, howmany, FFTW_MPI_DEFAULT_BLOCK, FFTW_MPI_DEFAULT_BLOCK,
                                                       MPI_COMM_WORLD, &n0, &start0, &n1, &start1);

         }

         //---------------------------------------------------------------------------
         // Plan a forward (real to complex) transform of howmany interleaved values per
         // grid point, from the padded real space layout, with k-space transposed
         //---------------------------------------------------------------------------
         fftw_plan plan_forward(const int howmany, double* in, fftw_complex* out, const unsigned flags){

            const ptrdiff_t n[3] = {Nx, Ny, Nz};

            return fftw_mpi_plan_many_dft_r2c(3, n, howmany, FFTW_MPI_DEFAULT_BLOCK, FFTW_MPI_DEFAULT_BLOCK,
                                              in, out, MPI_COMM_WORLD, flags | FFTW_MPI_TRANSPOSED_OUT);

         }

         //---------------------------------------------------------------------------
         // Plan an inverse (complex to real) transform of howmany interleaved values per
         // grid point, from transposed k-space to the padded real space layout
         //---------------------------------------------------------------------------
         fftw_plan plan_inverse(const int howmany, fftw_complex* in, double* out, const unsigned flags){

            const ptrdiff_t n[3] = {Nx, Ny, Nz};

            return fftw_mpi_plan_many_dft_c2r(3, n, howmany, FFTW_MPI_DEFAULT_BLOCK, FFTW_MPI_DEFAULT_BLOCK,
                                              in, out, MPI_COMM_WORLD, flags | FFTW_MPI_TRANSPOSED_IN);

         }

      } // end of namespace atomistic_fft

   } // end of namespace internal

} // end of namespace dipole

#endif
