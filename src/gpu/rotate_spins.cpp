//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2026. All rights reserved.
//
//------------------------------------------------------------------------------

// C++ standard library headers
#include <iostream>

// Vampire headers
#include "errors.hpp"
#include "gpu.hpp"
#include "cuda.hpp"

namespace gpu{

//------------------------------------------------------------------------------
// Wrapper function to rotate all spins on the device by angle (degrees) around
// a unit vector axis (e.g. the rotation in effective-damping)
//------------------------------------------------------------------------------
void rotate_spins_around_axis(const std::vector<double>& axis, const double angle){

   if(err::check==true) std::cout << "gpu::rotate_spins_around_axis has been called" << std::endl;

   // check for gpu functions and data initialised
   if( !gpu::initialized ) return;

   #ifdef CUDA
      vcuda::rotate_spins_around_axis(axis, angle);
   #endif

   return;

}

} // end of gpu namespace
