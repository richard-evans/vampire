#ifndef CUDA_H_
#define CUDA_H_
#include <vector>
//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2015. All rights reserved.
//
//------------------------------------------------------------------------------
#include <vector>

namespace vcuda{

#ifdef CUDA

   //-----------------------------------------------------------------------------
   // Variables used for cuda GPU acceleration
   //-----------------------------------------------------------------------------

   //-----------------------------------------------------------------------------
   // Functions for cuda GPU acceleration
   //-----------------------------------------------------------------------------
   extern bool initialize(bool cpu_stats);
   extern bool initialize_dipole();
   extern void llg_heun();
   extern void quantum_llg(); // open-system LLG of the quantum module (src/cuda/quantum.cu)
   extern void stats_update();
   extern void finalize();
   extern void transfer_spin_positions_from_gpu_to_cpu();
   extern void invalidate_host_spins();
   extern void update_host_spins();
   extern void rotate_spins_around_axis(const std::vector<double>& axis, const double angle);
   extern void transfer_dipole_fields_from_cpu_to_gpu();
   extern void transfer_dipole_cells_fields_from_gpu_to_cpu();
   extern void update_dipolar_fields();
   extern void mc_step();
   extern void fdt_gather(const std::vector<int>& probe, std::vector<double>& s, std::vector<double>& h); // FDT monitor

   namespace config{
      extern void synchronise();
   }

   namespace stats
   {
      void update ();
      void get ();
      void reset ();
   } /* stats */

#endif

} // end of vcuda namespace

#endif //CUDA_H_
