//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2026. All rights reserved.
//
//------------------------------------------------------------------------------

// C++ standard library headers
#include <cmath>
#include <vector>

// Vampire headers
#include "atoms.hpp"
#include "cuda.hpp"

// Local cuda headers
#include "cuda_utils.hpp"
#include "data.hpp"
#include "internal.hpp"
#include "llg_heun.hpp"
#include "typedefs.hpp"

// Conditional compilation of all cuda code
#ifdef CUDA

// namespace aliasing for brevity
namespace cu = vcuda::internal;

namespace vcuda{

namespace internal{

//------------------------------------------------------------------------------
// Kernel to rotate all spins by angle phi around the unit vector (u,v,w) using
// the Rodrigues rotation formula
//
//    S' = S cos(phi) + (u x S) sin(phi) + u (u . S) (1 - cos(phi))
//
//------------------------------------------------------------------------------
__global__ void rotate_spins_kernel(cu_real_t * x_spin, cu_real_t * y_spin, cu_real_t * z_spin,
                                    const cu_real_t u, const cu_real_t v, const cu_real_t w,
                                    const cu_real_t cos_phi, const cu_real_t sin_phi,
                                    const size_t num_atoms){

   for(size_t atom = blockIdx.x * blockDim.x + threadIdx.x; atom < num_atoms; atom += blockDim.x * gridDim.x){

      const cu_real_t x = x_spin[atom];
      const cu_real_t y = y_spin[atom];
      const cu_real_t z = z_spin[atom];

      const cu_real_t dot = x*u + y*v + z*w;
      const cu_real_t one_minus_cos_phi = 1.0 - cos_phi;

      x_spin[atom] = u * dot * one_minus_cos_phi + x * cos_phi + (-w * y + v * z) * sin_phi;
      y_spin[atom] = v * dot * one_minus_cos_phi + y * cos_phi + ( w * x - u * z) * sin_phi;
      z_spin[atom] = w * dot * one_minus_cos_phi + z * cos_phi + (-v * x + u * y) * sin_phi;

   }

}

} // end of internal namespace

//------------------------------------------------------------------------------
// Function to rotate all spins on the device by angle (degrees) around a unit
// vector axis, for programs that rotate the spins during a simulation (e.g.
// effective-damping) while the device holds them
//------------------------------------------------------------------------------
void rotate_spins_around_axis(const std::vector<double>& axis, const double angle){

   const double phi = angle * M_PI / 180.0;
   const size_t num_atoms = ::atoms::num_atoms;

   cu::rotate_spins_kernel <<< cu::grid_size, cu::block_size >>> (
      cu::atoms::d_x_spin, cu::atoms::d_y_spin, cu::atoms::d_z_spin,
      axis[0], axis[1], axis[2], cos(phi), sin(phi), num_atoms);

   check_cuda_errors(__FILE__, __LINE__);

   // the Heun corrector starts each step from its own copy of the spins, which must be rotated as well
   if(cu::llg::initialized){
      const size_t num_bytes = num_atoms * sizeof(cu::cu_real_t);
      cudaMemcpy(cu::llg::d_x_spin_buffer, cu::atoms::d_x_spin, num_bytes, cudaMemcpyDeviceToDevice);
      cudaMemcpy(cu::llg::d_y_spin_buffer, cu::atoms::d_y_spin, num_bytes, cudaMemcpyDeviceToDevice);
      cudaMemcpy(cu::llg::d_z_spin_buffer, cu::atoms::d_z_spin, num_bytes, cudaMemcpyDeviceToDevice);
      check_cuda_errors(__FILE__, __LINE__);
   }

   return;

}

} // end of vcuda namespace

#endif
