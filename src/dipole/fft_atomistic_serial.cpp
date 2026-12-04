//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Matthew Ellis and Richard F L Evans 2026. All rights reserved.
//
//------------------------------------------------------------------------------
//
// Serial version of the grid decomposition and communication of the atomistic
// FFT dipole solver (fft_atomistic.cpp). The single process holds the whole grid,
// so the exchange of moments and fields between the atoms and their grid points
// is a copy. The parallel version is in fft_atomistic_parallel.cpp.
//------------------------------------------------------------------------------

// only for the serial build with FFTW
#if defined(FFT) && !defined(MPICF)

// C++ standard library headers
#include <iostream>
#include <string>
#include <vector>

// Vampire headers
#include "atoms.hpp"
#include "errors.hpp"

#ifdef FFTW_OMP
#include <omp.h>
#endif

// dipole module headers
#include "internal.hpp"

namespace dipole{

   namespace internal{

      namespace atomistic_fft{

         //---------------------------------------------------------------------------
         // Initialise FFTW (threads, if enabled)
         //---------------------------------------------------------------------------
         void initialize_fftw(){

            #ifdef FFTW_OMP
               if(fftw_init_threads() == 0) std::cout << "Error initialising threads for FFTW!" << std::endl;
               const int num_threads = omp_get_max_threads();
               std::cout << "Planning FFT with Nthreads = " << num_threads << std::endl;
               fftw_plan_with_nthreads(num_threads);
            #endif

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
         // Stop if an error was found (message empty if not)
         //---------------------------------------------------------------------------
         void stop_on_error(const std::string& message){

            if(!message.empty()) err::fatal(message);

            return;

         }

         //---------------------------------------------------------------------------
         // Combine the range of unit cells and the number of atoms on each site of
         // every process: in serial there is nothing to combine
         //---------------------------------------------------------------------------
         void combine_site_search(int64_t cmin[3], int64_t cmax[3], std::vector<int>& magnetic_atoms_on_site,
                                  std::vector<int>& sensor_atoms_on_site){
            return;
         }

         //---------------------------------------------------------------------------
         // x planes of the grid held by this process: all of them
         //---------------------------------------------------------------------------
         void slab_decomposition(int64_t& local_nx,      // number of x planes held by this process
                                 int64_t& local_x_start){ // first x plane held by this process

            local_nx = Nx;
            local_x_start = 0;
            num_local_k = int64_t(Nx) * int64_t(Ny) * int64_t(Nz/2+1);

            return;

         }

         //---------------------------------------------------------------------------
         // Process holding the x plane x of the grid, and the position of the plane in
         // its slab: the only process holds the whole grid
         //---------------------------------------------------------------------------
         void grid_point_process(const int64_t x, int& process, int64_t& x_local){

            process = 0;
            x_local = x;

            return;

         }

         //---------------------------------------------------------------------------
         // Set up the exchange of moments and fields between the atoms and their grid
         // points: every atom with a grid point (atom_process 0) is sent, and the
         // offsets of the atoms received are those of the atoms sent
         //---------------------------------------------------------------------------
         void setup_exchange(const std::vector<int>& atom_process,       // process of each atom's grid point
                             const std::vector<int64_t>& atom_m_offset,  // offset of each atom in M_r (-1 if none)
                             const std::vector<int64_t>& atom_h_offset){ // offset of each atom in H_r

            send_atoms.clear();
            recv_m_offset.clear();
            recv_h_offset.clear();
            atom_send_index.assign(atoms::num_atoms, -1);

            for(size_t atom = 0; atom < atom_process.size(); atom++){
               if(atom_process[atom] < 0) continue;
               atom_send_index[atom] = send_atoms.size();
               send_atoms.push_back(atom);
               recv_m_offset.push_back(atom_m_offset[atom]);
               recv_h_offset.push_back(atom_h_offset[atom]);
            }

            send_buffer.assign(3*send_atoms.size(), 0.0);
            recv_buffer.assign(3*send_atoms.size(), 0.0);

            return;

         }

         //---------------------------------------------------------------------------
         // Send the moments of the atoms (send_buffer) to their grid points (recv_buffer)
         //---------------------------------------------------------------------------
         void exchange_moments(){

            recv_buffer = send_buffer;

            return;

         }

         //---------------------------------------------------------------------------
         // Send the fields at the grid points (recv_buffer) back to the atoms (send_buffer)
         //---------------------------------------------------------------------------
         void exchange_fields(){

            send_buffer = recv_buffer;

            return;

         }

         //---------------------------------------------------------------------------
         // Largest value over the processes: the value itself in serial
         //---------------------------------------------------------------------------
         double max_over_processes(const double value){
            return value;
         }

         //---------------------------------------------------------------------------
         // Number of complex values to allocate for howmany values per grid point (the
         // real space array holds twice as many doubles)
         //---------------------------------------------------------------------------
         int64_t local_complex_size(const int howmany){
            return int64_t(Nx) * int64_t(Ny) * int64_t(Nz/2+1) * int64_t(howmany);
         }

         //---------------------------------------------------------------------------
         // Plan a forward (real to complex) transform of howmany interleaved values per
         // grid point, from the padded real space layout [x][y][z, padded to Nz_padded]
         //---------------------------------------------------------------------------
         fftw_plan plan_forward(const int howmany, double* in, fftw_complex* out, const unsigned flags){

            int n[3] = {Nx, Ny, Nz};
            int real_embed[3] = {Nx, Ny, Nz_padded};

            return fftw_plan_many_dft_r2c(3, n, howmany, in, real_embed, howmany, 1,
                                          out, nullptr, howmany, 1, flags);

         }

         //---------------------------------------------------------------------------
         // Plan an inverse (complex to real) transform of howmany interleaved values per
         // grid point, to the padded real space layout
         //---------------------------------------------------------------------------
         fftw_plan plan_inverse(const int howmany, fftw_complex* in, double* out, const unsigned flags){

            int n[3] = {Nx, Ny, Nz};
            int real_embed[3] = {Nx, Ny, Nz_padded};

            return fftw_plan_many_dft_c2r(3, n, howmany, in, nullptr, howmany, 1,
                                          out, real_embed, howmany, 1, flags);

         }

      } // end of namespace atomistic_fft

   } // end of namespace internal

} // end of namespace dipole

#endif
