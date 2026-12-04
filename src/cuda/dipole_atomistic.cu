//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Matthew Ellis and Richard F L Evans 2026. All rights reserved.
//
//------------------------------------------------------------------------------
//
// GPU version of the atomistic dipole solver (dipole:solver = atomistic): the
// field of every atom at every other atom, summed directly, as the CPU solver
// (src/dipole/atomistic.cpp) does:
//
//    B_i = mu_0 / (4 pi) sum_{j != i} (3 e_ij (e_ij . mu_j) - mu_j) / r_ij^3
//          + (2/3) mu_0 mu_i / V_atom
//
// Each thread sums the field at one atom. The positions and moments of the atoms
// are read in tiles of one block's size held in shared memory, so that each is
// read from global memory once per block. The cost grows as the square of the
// number of atoms; dipole:solver = atomistic-fft gives the same field in N log N.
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

// namespace aliasing for brevity
namespace cu = vcuda::internal;

namespace vcuda{

namespace internal{

namespace atomistic_dipole{

   //---------------------------------------------------------------------------
   // Data on the GPU
   //---------------------------------------------------------------------------
   bool initialised = false;

   const int tile_size = 128; // atoms per tile (threads per block)

   cu_real_t* d_x = nullptr; // atomic coordinates (Angstroms)
   cu_real_t* d_y = nullptr;
   cu_real_t* d_z = nullptr;
   cu_real_t* d_moment = nullptr; // moment of each atom (bohr magnetons), zero for non-magnetic atoms
   int* d_has_field = nullptr;    // 1 for atoms with a field (magnetic atoms and sensors)

   cu_real_t prefactor = 0.0;    // mu_0 muB / (4 pi Ang^3) (T)
   cu_real_t self_factor = 0.0;  // self term (2/3) mu_0 mu / V_atom per bohr magneton (T)
   cu_real_t demag_factor = 0.0; // mu_0 mu / V_atom per bohr magneton (T)

   int count = 0;           // number of field updates
   double total_time = 0.0; // total time of the field updates (s)

   //---------------------------------------------------------------------------
   // Copy a host array of doubles to the GPU in the precision of the build
   //---------------------------------------------------------------------------
   void copy_to_device(const std::vector<double>& host, cu_real_t*& device){
      std::vector<cu_real_t> buffer(host.begin(), host.end());
      cudaMalloc((void**)&device, buffer.size()*sizeof(cu_real_t));
      cudaMemcpy(device, buffer.data(), buffer.size()*sizeof(cu_real_t), cudaMemcpyHostToDevice);
      return;
   }

   //---------------------------------------------------------------------------
   // Kernel to sum the dipole field at each atom (one thread per atom, blocks of
   // tile_size threads)
   //---------------------------------------------------------------------------
   __global__ void direct_sum_kernel(const cu_real_t* x, const cu_real_t* y, const cu_real_t* z,
                                     const cu_real_t* x_spin, const cu_real_t* y_spin, const cu_real_t* z_spin,
                                     const cu_real_t* moment, const int* has_field,
                                     const cu_real_t prefactor, const cu_real_t self_factor, const cu_real_t demag_factor,
                                     cu_real_t* x_dip_field, cu_real_t* y_dip_field, cu_real_t* z_dip_field,
                                     cu_real_t* x_mu0H_field, cu_real_t* y_mu0H_field, cu_real_t* z_mu0H_field,
                                     const int num_atoms){

      // positions and moments of the atoms of a tile
      __shared__ cu_real_t tile_x[tile_size];
      __shared__ cu_real_t tile_y[tile_size];
      __shared__ cu_real_t tile_z[tile_size];
      __shared__ cu_real_t tile_mx[tile_size];
      __shared__ cu_real_t tile_my[tile_size];
      __shared__ cu_real_t tile_mz[tile_size];

      const int atom_i = blockIdx.x * blockDim.x + threadIdx.x;
      const bool active = atom_i < num_atoms;

      // coordinates of atom i
      const cu_real_t xi = active ? x[atom_i] : cu_real_t(0.0);
      const cu_real_t yi = active ? y[atom_i] : cu_real_t(0.0);
      const cu_real_t zi = active ? z[atom_i] : cu_real_t(0.0);

      cu_real_t bx = 0.0;
      cu_real_t by = 0.0;
      cu_real_t bz = 0.0;

      // every thread of the block loads one atom of each tile
      for(int first = 0; first < num_atoms; first += tile_size){

         const int atom_j = first + threadIdx.x;
         if(atom_j < num_atoms){
            const cu_real_t mj = moment[atom_j];
            tile_x[threadIdx.x]  = x[atom_j];
            tile_y[threadIdx.x]  = y[atom_j];
            tile_z[threadIdx.x]  = z[atom_j];
            tile_mx[threadIdx.x] = x_spin[atom_j] * mj;
            tile_my[threadIdx.x] = y_spin[atom_j] * mj;
            tile_mz[threadIdx.x] = z_spin[atom_j] * mj;
         }
         __syncthreads();

         const int num_in_tile = (num_atoms - first < tile_size) ? num_atoms - first : tile_size;

         if(active){
            for(int j = 0; j < num_in_tile; j++){

               if(first + j == atom_i) continue;

               // position vector i -> j
               const cu_real_t rx = tile_x[j] - xi;
               const cu_real_t ry = tile_y[j] - yi;
               const cu_real_t rz = tile_z[j] - zi;

               // reciprocal of the distance, unit vector i -> j and 1/r^3
               const cu_real_t rij = cu_real_t(1.0) / sqrt(rx*rx + ry*ry + rz*rz);
               const cu_real_t ex = rx*rij;
               const cu_real_t ey = ry*rij;
               const cu_real_t ez = rz*rij;
               const cu_real_t rij3 = rij*rij*rij;

               const cu_real_t rdotm = ex*tile_mx[j] + ey*tile_my[j] + ez*tile_mz[j];

               bx += (cu_real_t(3.0)*ex*rdotm - tile_mx[j]) * rij3;
               by += (cu_real_t(3.0)*ey*rdotm - tile_my[j]) * rij3;
               bz += (cu_real_t(3.0)*ez*rdotm - tile_mz[j]) * rij3;

            }
         }
         __syncthreads();

      }

      if(!active) return;

      // non-magnetic atoms have a field only as sensors
      if(has_field[atom_i] == 0){
         x_dip_field[atom_i] = 0.0;
         y_dip_field[atom_i] = 0.0;
         z_dip_field[atom_i] = 0.0;
         x_mu0H_field[atom_i] = 0.0;
         y_mu0H_field[atom_i] = 0.0;
         z_mu0H_field[atom_i] = 0.0;
         return;
      }

      // field with the self term (2/3) mu_0 mu / V_atom; mu_0 H = B - mu_0 mu / V_atom
      const cu_real_t mu = moment[atom_i];
      const cu_real_t mx = x_spin[atom_i] * mu;
      const cu_real_t my = y_spin[atom_i] * mu;
      const cu_real_t mz = z_spin[atom_i] * mu;
      const cu_real_t Bx = prefactor * bx + self_factor * mx;
      const cu_real_t By = prefactor * by + self_factor * my;
      const cu_real_t Bz = prefactor * bz + self_factor * mz;
      x_dip_field[atom_i] = Bx;
      y_dip_field[atom_i] = By;
      z_dip_field[atom_i] = Bz;
      x_mu0H_field[atom_i] = Bx - demag_factor * mx;
      y_mu0H_field[atom_i] = By - demag_factor * my;
      z_mu0H_field[atom_i] = Bz - demag_factor * mz;

   }

   //---------------------------------------------------------------------------
   // Function to copy the coordinates and moments of the atoms to the GPU
   //---------------------------------------------------------------------------
   bool initialize(){

      ::dipole::atomistic_data_t data;
      if(!::dipole::get_atomistic_data(data) || int(data.x.size()) != ::atoms::num_atoms){
         std::cerr << "Error - the atomistic dipole solver is not set up on the CPU" << std::endl;
         return false;
      }

      const int num_atoms = ::atoms::num_atoms;

      copy_to_device(data.x, d_x);
      copy_to_device(data.y, d_y);
      copy_to_device(data.z, d_z);
      copy_to_device(data.moment, d_moment);
      cudaMalloc((void**)&d_has_field, num_atoms*sizeof(int));
      cudaMemcpy(d_has_field, data.has_field.data(), num_atoms*sizeof(int), cudaMemcpyHostToDevice);
      if(cudaGetLastError() != cudaSuccess){
         std::cerr     << "Error - not enough GPU memory for the atomistic dipole solver" << std::endl;
         zlog << zTs() << "Error - not enough GPU memory for the atomistic dipole solver" << std::endl;
         return false;
      }

      prefactor = data.prefactor;
      self_factor = data.self_factor;
      demag_factor = data.demag_factor;

      zlog << zTs() << "Atomistic dipole field calculation initialised on the GPU" << std::endl;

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
      const int num_blocks = (num_atoms + tile_size - 1) / tile_size;

      direct_sum_kernel <<< num_blocks, tile_size >>> (
            d_x, d_y, d_z, cu::atoms::d_x_spin, cu::atoms::d_y_spin, cu::atoms::d_z_spin,
            d_moment, d_has_field, prefactor, self_factor, demag_factor,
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
         std::cout     << "Average atomistic dipole field update time (GPU) = " << average_time << " s ("
                       << count << " updates)" << std::endl;
         zlog << zTs() << "Average atomistic dipole field update time (GPU) = " << average_time << " s ("
                       << count << " updates)" << std::endl;
      }

      cudaFree(d_x);
      cudaFree(d_y);
      cudaFree(d_z);
      cudaFree(d_moment);
      cudaFree(d_has_field);

      initialised = false;

      return;

   }

} // end of namespace atomistic_dipole

} // end of namespace internal

} // end of namespace vcuda

#endif
