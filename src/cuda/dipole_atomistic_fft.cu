//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Matthew Ellis and Richard F L Evans 2026. All rights reserved.
//
//------------------------------------------------------------------------------
//
// GPU version of the atomistic FFT dipole solver (dipole:solver = atomistic-fft),
// with cuFFT. The CPU solver (src/dipole/fft_atomistic.cpp) sets up the grid of
// unit cells, the place of each atom on it and the k-space dipole tensors (with
// FFTW, once); they are copied to the GPU, and each field update is done there:
//
//    1. the moments of the atoms are put on the real space grid
//    2. forward transform of every site and component (one batched cuFFT plan)
//    3. H_f(k) = sum_t K_ft(k) . M_t(k) at every wave vector (one thread each)
//    4. inverse transform of every field site and component
//    5. the field of each atom is read from the grid, with the self term
//       (2/3) mu_0 mu / V_atom added, as in the CPU solver
//
// The arrays have the same layout as the serial CPU solver: real space
// [x][y][z, padded to 2 (Nz/2+1)][site][component], k-space [k][site][component],
// so the tensors are copied as they are. cuFFT and FFTW use the same sign and
// normalisation, and the CPU tensors include the 1/(Nx Ny Nz) normalisation.
// The transforms and products are in the precision of the GPU build (cu_real_t).
//------------------------------------------------------------------------------

// C++ standard library headers
#include <iostream>
#include <vector>

// Vampire headers
#include "atoms.hpp"
#include "cuda.hpp"
#include "dipole.hpp"
#include "errors.hpp"
#include "vio.hpp"
#include "vutil.hpp"

// Local cuda headers
#include "cuda_utils.hpp"
#include "data.hpp"
#include "internal.hpp"

// Conditional compilation of all cuda code
#ifdef CUDA

#include <cufft.h>

// namespace aliasing for brevity
namespace cu = vcuda::internal;

namespace vcuda{

namespace internal{

namespace atomistic_fft{

   //---------------------------------------------------------------------------
   // Complex type and transforms in the precision of the build
   //---------------------------------------------------------------------------
   #ifdef CUDA_DP
      typedef cufftDoubleComplex cu_complex_t;
      const cufftType forward_type = CUFFT_D2Z;
      const cufftType inverse_type = CUFFT_Z2D;
   #else
      typedef cufftComplex cu_complex_t;
      const cufftType forward_type = CUFFT_R2C;
      const cufftType inverse_type = CUFFT_C2R;
   #endif

   //---------------------------------------------------------------------------
   // Data on the GPU
   //---------------------------------------------------------------------------
   bool initialised = false;

   int num_sites = 0;        // number of source sites
   int num_sensor_sites = 0; // number of sensor sites
   int num_pairs = 0;        // number of source site pairs s <= t
   int64_t num_k = 0;        // number of wave vectors
   int64_t num_real = 0;     // number of real space grid points (padded)

   cu_real_t*    d_M_r = nullptr; // real space moments, [x][y][z][source site][component]
   cu_real_t*    d_H_r = nullptr; // real space field,   [x][y][z][field site][component]
   cu_complex_t* d_M_k = nullptr; // k-space moments,    [k][source site][component]
   cu_complex_t* d_H_k = nullptr; // k-space field,      [k][field site][component]
   cu_complex_t* d_K_k = nullptr; // k-space source tensors, [k][pair][6 components]
   cu_complex_t* d_S_k = nullptr; // k-space sensor tensors, [k][sensor site][source site][6 components]
   int*          d_pair_index = nullptr; // index of the stored tensor of sites s, t

   int64_t*   d_atom_m_offset = nullptr; // offset of each atom's moment in d_M_r (-1 if none)
   int64_t*   d_atom_h_offset = nullptr; // offset of each atom's field in d_H_r (-1 if none)
   cu_real_t* d_atom_moment = nullptr;   // moment of each atom (bohr magnetons)

   cufftHandle plan_M; // forward transform of the moments
   cufftHandle plan_H; // inverse transform of the fields

   cu_real_t self_factor = 0.0;  // self term (2/3) mu_0 mu / V_atom per bohr magneton (T)
   cu_real_t demag_factor = 0.0; // mu_0 mu / V_atom per bohr magneton (T)

   int count = 0;           // number of field updates
   double total_time = 0.0; // total time of the field updates (s)

   // index of the 6 stored components of a symmetric tensor: xx xy xz yy yz zz
   __constant__ int tensor_component[3][3] = { {0, 1, 2}, {1, 3, 4}, {2, 4, 5} };

   //---------------------------------------------------------------------------
   // Stop with a message if a cuFFT call failed
   //---------------------------------------------------------------------------
   void check_cufft(const cufftResult result, const char* what){
      if(result != CUFFT_SUCCESS){
         std::cerr     << "Error - cuFFT failed to " << what << " (cufftResult " << int(result) << ")" << std::endl;
         zlog << zTs() << "Error - cuFFT failed to " << what << " (cufftResult " << int(result) << ")" << std::endl;
         err::vexit();
      }
      return;
   }

   //---------------------------------------------------------------------------
   // Copy n double values from the host to the GPU in the precision of the build
   //---------------------------------------------------------------------------
   void copy_to_device(const double* host, cu_real_t* device, const int64_t n){
      #ifdef CUDA_DP
         cudaMemcpy(device, host, n*sizeof(double), cudaMemcpyHostToDevice);
      #else
         // convert in blocks, so that the host needs little extra memory
         const int64_t block = 1 << 24;
         std::vector<cu_real_t> buffer(block);
         for(int64_t first = 0; first < n; first += block){
            const int64_t m = (n - first < block) ? n - first : block;
            for(int64_t i = 0; i < m; i++) buffer[i] = cu_real_t(host[first + i]);
            cudaMemcpy(device + first, buffer.data(), m*sizeof(cu_real_t), cudaMemcpyHostToDevice);
         }
      #endif
      return;
   }

   //---------------------------------------------------------------------------
   // Plan a batched 3D transform of howmany interleaved values per grid point, from
   // (forward) or to (inverse) the padded real space layout
   //---------------------------------------------------------------------------
   void make_plan(cufftHandle& plan, const cufftType type, const int Nx, const int Ny, const int Nz,
                  const int Nz_padded, const int howmany, size_t& work_size){

      long long n[3]             = {Nx, Ny, Nz};
      long long real_embed[3]    = {Nx, Ny, Nz_padded};
      long long complex_embed[3] = {Nx, Ny, Nz/2+1};
      const bool forward = (type == CUFFT_R2C || type == CUFFT_D2Z);

      check_cufft(cufftCreate(&plan), "create a plan");
      check_cufft(cufftMakePlanMany64(plan, 3, n,
                                      forward ? real_embed : complex_embed, howmany, 1,
                                      forward ? complex_embed : real_embed, howmany, 1,
                                      type, howmany, &work_size), "plan the transforms");

      return;

   }

   //---------------------------------------------------------------------------
   // Kernel to put the moments of the magnetic atoms on the real space grid
   //---------------------------------------------------------------------------
   __global__ void moments_to_grid_kernel(const cu_real_t* x_spin, const cu_real_t* y_spin, const cu_real_t* z_spin,
                                          const cu_real_t* moment, const int64_t* m_offset,
                                          cu_real_t* M_r, const int num_atoms){

      for(int atom = blockIdx.x * blockDim.x + threadIdx.x; atom < num_atoms; atom += blockDim.x * gridDim.x){
         const int64_t m = m_offset[atom];
         if(m < 0) continue;
         const cu_real_t mu = moment[atom];
         M_r[m]     = x_spin[atom] * mu;
         M_r[m + 1] = y_spin[atom] * mu;
         M_r[m + 2] = z_spin[atom] * mu;
      }

   }

   //---------------------------------------------------------------------------
   // Kernel for the k-space product H_f(k) = sum_t K_ft(k) . M_t(k) at every wave
   // vector: K_st = conj(K_ts) for source sites s > t, K_rt for sensor sites r
   //---------------------------------------------------------------------------
   __global__ void tensor_product_kernel(const cu_complex_t* M_k, const cu_complex_t* K_k, const cu_complex_t* S_k,
                                         const int* pair_index, cu_complex_t* H_k,
                                         const int num_sites, const int num_sensor_sites, const int num_pairs,
                                         const int64_t num_k){

      const int m_stride = 3*num_sites;
      const int h_stride = 3*(num_sites + num_sensor_sites);

      for(int64_t p = blockIdx.x * blockDim.x + threadIdx.x; p < num_k; p += int64_t(blockDim.x) * gridDim.x){

         const cu_complex_t* M = &M_k[p*m_stride];
         const cu_complex_t* K = &K_k[p*6*num_pairs];
         cu_complex_t* H = &H_k[p*h_stride];

         for(int s = 0; s < num_sites; s++){
            for(int b = 0; b < 3; b++){
               cu_real_t h_re = 0.0;
               cu_real_t h_im = 0.0;
               for(int t = 0; t < num_sites; t++){
                  const cu_real_t sign = (s > t) ? -1.0 : 1.0; // complex conjugate for s > t
                  const cu_complex_t* Kst = &K[6*pair_index[s*num_sites + t]];
                  for(int c = 0; c < 3; c++){
                     const cu_real_t k_re = Kst[tensor_component[b][c]].x;
                     const cu_real_t k_im = sign * Kst[tensor_component[b][c]].y;
                     const cu_real_t m_re = M[3*t + c].x;
                     const cu_real_t m_im = M[3*t + c].y;
                     h_re += k_re * m_re - k_im * m_im;
                     h_im += k_re * m_im + k_im * m_re;
                  }
               }
               H[3*s + b].x = h_re;
               H[3*s + b].y = h_im;
            }
         }

         for(int r = 0; r < num_sensor_sites; r++){
            const cu_complex_t* S = &S_k[p*6*num_sensor_sites*num_sites + 6*r*num_sites];
            for(int b = 0; b < 3; b++){
               cu_real_t h_re = 0.0;
               cu_real_t h_im = 0.0;
               for(int t = 0; t < num_sites; t++){
                  const cu_complex_t* Krt = &S[6*t];
                  for(int c = 0; c < 3; c++){
                     const cu_real_t k_re = Krt[tensor_component[b][c]].x;
                     const cu_real_t k_im = Krt[tensor_component[b][c]].y;
                     const cu_real_t m_re = M[3*t + c].x;
                     const cu_real_t m_im = M[3*t + c].y;
                     h_re += k_re * m_re - k_im * m_im;
                     h_im += k_re * m_im + k_im * m_re;
                  }
               }
               H[3*(num_sites + r) + b].x = h_re;
               H[3*(num_sites + r) + b].y = h_im;
            }
         }

      }

   }

   //---------------------------------------------------------------------------
   // Kernel to read the field of each atom from the grid and add the self term
   // (2/3) mu_0 mu / V_atom; mu_0 H = B - mu_0 mu / V_atom for the magnetostatic
   // energy. Atoms without a field (non-magnetic atoms that are not sensors) get zero.
   //---------------------------------------------------------------------------
   __global__ void grid_to_fields_kernel(const cu_real_t* x_spin, const cu_real_t* y_spin, const cu_real_t* z_spin,
                                         const cu_real_t* moment, const int64_t* h_offset, const cu_real_t* H_r,
                                         const cu_real_t self_factor, const cu_real_t demag_factor,
                                         cu_real_t* x_dip_field, cu_real_t* y_dip_field, cu_real_t* z_dip_field,
                                         cu_real_t* x_mu0H_field, cu_real_t* y_mu0H_field, cu_real_t* z_mu0H_field,
                                         const int num_atoms){

      for(int atom = blockIdx.x * blockDim.x + threadIdx.x; atom < num_atoms; atom += blockDim.x * gridDim.x){
         const int64_t h = h_offset[atom];
         const cu_real_t mu = moment[atom];
         const cu_real_t hx = (h < 0) ? cu_real_t(0.0) : H_r[h];
         const cu_real_t hy = (h < 0) ? cu_real_t(0.0) : H_r[h + 1];
         const cu_real_t hz = (h < 0) ? cu_real_t(0.0) : H_r[h + 2];
         const cu_real_t bx = hx + self_factor * x_spin[atom] * mu;
         const cu_real_t by = hy + self_factor * y_spin[atom] * mu;
         const cu_real_t bz = hz + self_factor * z_spin[atom] * mu;
         x_dip_field[atom] = bx;
         y_dip_field[atom] = by;
         z_dip_field[atom] = bz;
         x_mu0H_field[atom] = bx - demag_factor * x_spin[atom] * mu;
         y_mu0H_field[atom] = by - demag_factor * y_spin[atom] * mu;
         z_mu0H_field[atom] = bz - demag_factor * z_spin[atom] * mu;
      }

   }

   //---------------------------------------------------------------------------
   // Function to copy the solver from the CPU to the GPU
   //---------------------------------------------------------------------------
   bool initialize(){

      ::dipole::atomistic_fft_data_t data;
      if(!::dipole::get_atomistic_fft_data(data)){
         std::cerr << "Error - the atomistic FFT dipole solver is not set up on the CPU" << std::endl;
         return false;
      }

      num_sites = data.num_sites;
      num_sensor_sites = data.num_sensor_sites;
      num_pairs = data.num_pairs;
      num_k = data.num_k;
      num_real = int64_t(data.Nx) * int64_t(data.Ny) * int64_t(data.Nz_padded);
      self_factor = data.self_factor;
      demag_factor = data.demag_factor;

      const int m_stride = 3*num_sites;
      const int h_stride = 3*(num_sites + num_sensor_sites);
      const int k_stride = 6*num_pairs;
      const int s_stride = 6*num_sensor_sites*num_sites;
      const int num_atoms = ::atoms::num_atoms;

      // memory needed on the GPU
      const double mem = ( double(num_real) * (m_stride + h_stride) * sizeof(cu_real_t)
                         + double(num_k) * (m_stride + h_stride + k_stride + s_stride) * sizeof(cu_complex_t)
                         + double(num_atoms) * (2*sizeof(int64_t) + sizeof(cu_real_t)) ) / 1.0e6;
      std::cout     << "Atomistic FFT dipole field calculation on the GPU requires " << mem << " MB of GPU memory" << std::endl;
      zlog << zTs() << "Atomistic FFT dipole field calculation on the GPU requires " << mem << " MB of GPU memory" << std::endl;

      // grids and tensors
      cudaMalloc((void**)&d_M_r, num_real*m_stride*sizeof(cu_real_t));
      cudaMalloc((void**)&d_H_r, num_real*h_stride*sizeof(cu_real_t));
      cudaMalloc((void**)&d_M_k, num_k*m_stride*sizeof(cu_complex_t));
      cudaMalloc((void**)&d_H_k, num_k*h_stride*sizeof(cu_complex_t));
      cudaMalloc((void**)&d_K_k, num_k*k_stride*sizeof(cu_complex_t));
      if(num_sensor_sites > 0) cudaMalloc((void**)&d_S_k, num_k*s_stride*sizeof(cu_complex_t));
      cudaMalloc((void**)&d_pair_index, num_sites*num_sites*sizeof(int));
      cudaMalloc((void**)&d_atom_m_offset, num_atoms*sizeof(int64_t));
      cudaMalloc((void**)&d_atom_h_offset, num_atoms*sizeof(int64_t));
      cudaMalloc((void**)&d_atom_moment, num_atoms*sizeof(cu_real_t));
      if(cudaGetLastError() != cudaSuccess){
         std::cerr     << "Error - not enough GPU memory for the atomistic FFT dipole solver" << std::endl;
         zlog << zTs() << "Error - not enough GPU memory for the atomistic FFT dipole solver" << std::endl;
         return false;
      }

      // grid points without a magnetic atom stay zero
      cudaMemset(d_M_r, 0, num_real*m_stride*sizeof(cu_real_t));

      // tensors (complex values as pairs of reals) and the places of the atoms
      copy_to_device(data.K_k, reinterpret_cast<cu_real_t*>(d_K_k), 2*num_k*k_stride);
      if(num_sensor_sites > 0) copy_to_device(data.S_k, reinterpret_cast<cu_real_t*>(d_S_k), 2*num_k*s_stride);
      cudaMemcpy(d_pair_index, data.pair_index, num_sites*num_sites*sizeof(int), cudaMemcpyHostToDevice);
      cudaMemcpy(d_atom_m_offset, data.atom_m_offset.data(), num_atoms*sizeof(int64_t), cudaMemcpyHostToDevice);
      cudaMemcpy(d_atom_h_offset, data.atom_h_offset.data(), num_atoms*sizeof(int64_t), cudaMemcpyHostToDevice);
      copy_to_device(data.atom_moment.data(), d_atom_moment, num_atoms);

      // plans of the transforms of all sites and components at once
      size_t work_M = 0, work_H = 0;
      make_plan(plan_M, forward_type, data.Nx, data.Ny, data.Nz, data.Nz_padded, m_stride, work_M);
      make_plan(plan_H, inverse_type, data.Nx, data.Ny, data.Nz, data.Nz_padded, h_stride, work_H);
      zlog << zTs() << "cuFFT work areas for the atomistic FFT dipole solver: " << double(work_M + work_H) / 1.0e6
           << " MB" << std::endl;

      check_cuda_errors(__FILE__, __LINE__);

      // the CPU transform arrays are no longer needed
      ::dipole::release_atomistic_fft_host_arrays();

      initialised = true;

      return true;

   }

   //---------------------------------------------------------------------------
   // Function to update the dipole field on the GPU
   //---------------------------------------------------------------------------
   void update(){

      vutil::vtimer_t timer;
      timer.start();

      const int num_atoms = ::atoms::num_atoms;

      // moments on the grid
      moments_to_grid_kernel <<< cu::grid_size, cu::block_size >>> (
            cu::atoms::d_x_spin, cu::atoms::d_y_spin, cu::atoms::d_z_spin,
            d_atom_moment, d_atom_m_offset, d_M_r, num_atoms);
      check_cuda_errors(__FILE__, __LINE__);

      // forward transform
      #ifdef CUDA_DP
         check_cufft(cufftExecD2Z(plan_M, d_M_r, d_M_k), "transform the moments");
      #else
         check_cufft(cufftExecR2C(plan_M, d_M_r, d_M_k), "transform the moments");
      #endif

      // k-space product
      tensor_product_kernel <<< cu::grid_size, cu::block_size >>> (
            d_M_k, d_K_k, d_S_k, d_pair_index, d_H_k, num_sites, num_sensor_sites, num_pairs, num_k);
      check_cuda_errors(__FILE__, __LINE__);

      // inverse transform
      #ifdef CUDA_DP
         check_cufft(cufftExecZ2D(plan_H, d_H_k, d_H_r), "transform the fields");
      #else
         check_cufft(cufftExecC2R(plan_H, d_H_k, d_H_r), "transform the fields");
      #endif

      // fields of the atoms
      grid_to_fields_kernel <<< cu::grid_size, cu::block_size >>> (
            cu::atoms::d_x_spin, cu::atoms::d_y_spin, cu::atoms::d_z_spin,
            d_atom_moment, d_atom_h_offset, d_H_r, self_factor, demag_factor,
            cu::d_x_dip_field, cu::d_y_dip_field, cu::d_z_dip_field,
            cu::d_x_mu0H_dip_field, cu::d_y_mu0H_dip_field, cu::d_z_mu0H_dip_field,
            num_atoms);
      check_cuda_errors(__FILE__, __LINE__);

      // wait for the GPU, so that the time is that of the update
      cudaDeviceSynchronize();
      timer.stop();
      total_time += timer.elapsed_time();
      count++;

      return;

   }

   //---------------------------------------------------------------------------
   // Function to report the update time and free the GPU memory
   //---------------------------------------------------------------------------
   void finalize(){

      if(!initialised) return;

      if(count > 0){
         const double average_time = total_time / double(count);
         std::cout     << "Average atomistic FFT dipole field update time (GPU) = " << average_time << " s ("
                       << count << " updates)" << std::endl;
         zlog << zTs() << "Average atomistic FFT dipole field update time (GPU) = " << average_time << " s ("
                       << count << " updates)" << std::endl;
      }

      cufftDestroy(plan_M);
      cufftDestroy(plan_H);

      cudaFree(d_M_r);
      cudaFree(d_H_r);
      cudaFree(d_M_k);
      cudaFree(d_H_k);
      cudaFree(d_K_k);
      if(d_S_k != nullptr) cudaFree(d_S_k);
      cudaFree(d_pair_index);
      cudaFree(d_atom_m_offset);
      cudaFree(d_atom_h_offset);
      cudaFree(d_atom_moment);

      initialised = false;

      return;

   }

} // end of namespace atomistic_fft

} // end of namespace internal

} // end of namespace vcuda

#endif
