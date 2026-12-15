//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Richard F L Evans 2026. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//
#ifdef MPICF
#include "atoms.hpp"
#include "material.hpp"
#include "errors.hpp"
#include "hamr.hpp"
#include "sim.hpp"

// integrate module headers
#include "integrate.hpp"
#include "internal.hpp"
#include "vmpi.hpp"

#include <algorithm>
#include <cmath>
#include <vector>


namespace integrate{
namespace internal{

int LLG_Heun_mpi(){
   //======================================================
   // Subroutine to perform a single LLG integration step
   //======================================================


      //----------------------------------------------------------
   // check calling of routine if error checking is activated
   //----------------------------------------------------------
   if(err::check==true){std::cout << "LLG_Heun_mpi has been called" << std::endl;}

   using namespace LLG_arrays;

   // Check for initialisation of LLG integration arrays
   if(LLG_set==false) LLGinit();

   // Atoms to integrate as [first, last+1) pairs: all local atoms, or the grains near the head (hamr:active-window)
   const std::vector<int> all_atoms = {0, vmpi::num_core_atoms + vmpi::num_bdry_atoms};
   const std::vector<int>& ranges = hamr::active_window_enabled() ? hamr::update_active_window() : all_atoms;

   //----------------------------------------
   // Local variables for system generation
   //----------------------------------------
   const int pre_comm_si = 0;
   const int pre_comm_ei = vmpi::num_core_atoms;
   const int post_comm_si = vmpi::num_core_atoms;
   const int post_comm_ei = vmpi::num_core_atoms+vmpi::num_bdry_atoms;

      //----------------------------------------
      // Initiate halo swap
      //----------------------------------------
      vmpi::mpi_init_halo_swap();

      //----------------------------------------
      // Calculate fields (core): spin fields of the atoms to integrate; the
      // external (thermal) fields of all core atoms, so that the thermal noise
      // of an atom does not depend on the window
      //----------------------------------------

      for(size_t r = 0; r < ranges.size(); r += 2){
         const int first = std::max(ranges[r], pre_comm_si);
         const int last  = std::min(ranges[r+1], pre_comm_ei);
         if(first < last) sim::calculate_spin_fields(first, last);
      }
      sim::calculate_external_fields(pre_comm_si,pre_comm_ei);

      //----------------------------------------
      // Calculate Euler Step (core), writing the predicted spins to the
      // storage arrays: the boundary fields still need the current spins
      //----------------------------------------

      for(size_t r = 0; r < ranges.size(); r += 2){
         const int first = std::max(ranges[r], pre_comm_si);
         const int last  = std::min(ranges[r+1], pre_comm_ei);
         heun_predictor(first, last, x_spin_storage_array, y_spin_storage_array, z_spin_storage_array);
      }

      //----------------------------------------
      // Complete halo swap
      //----------------------------------------
      vmpi::mpi_complete_halo_swap();

      //----------------------------------------
      // Calculate fields (boundary)
      //----------------------------------------

      for(size_t r = 0; r < ranges.size(); r += 2){
         const int first = std::max(ranges[r], post_comm_si);
         const int last  = std::min(ranges[r+1], post_comm_ei);
         if(first < last) sim::calculate_spin_fields(first, last);
      }
      sim::calculate_external_fields(post_comm_si,post_comm_ei);

      //----------------------------------------
      // Calculate Euler Step (boundary)
      //----------------------------------------

      for(size_t r = 0; r < ranges.size(); r += 2){
         const int first = std::max(ranges[r], post_comm_si);
         const int last  = std::min(ranges[r+1], post_comm_ei);
         heun_predictor(first, last, x_spin_storage_array, y_spin_storage_array, z_spin_storage_array);
      }

      //----------------------------------------
      // Copy new spins to spin array (all)
      //----------------------------------------
      for(size_t r = 0; r < ranges.size(); r += 2) for(int atom = std::max(ranges[r], pre_comm_si); atom < std::min(ranges[r+1], post_comm_ei); atom++){
         atoms::x_spin_array[atom]=x_spin_storage_array[atom];
         atoms::y_spin_array[atom]=y_spin_storage_array[atom];
         atoms::z_spin_array[atom]=z_spin_storage_array[atom];
      }

      //------------------------------------------
      // Initiate second halo swap
      //------------------------------------------
      vmpi::mpi_init_halo_swap();

      //------------------------------------------
      // Recalculate spin dependent fields (core)
      //------------------------------------------

      for(size_t r = 0; r < ranges.size(); r += 2){
         const int first = std::max(ranges[r], pre_comm_si);
         const int last  = std::min(ranges[r+1], pre_comm_ei);
         if(first < last) sim::calculate_spin_fields(first, last);
      }

      //----------------------------------------
      // Calculate Heun Gradients (core)
      //----------------------------------------

      for(size_t r = 0; r < ranges.size(); r += 2){
         const int first = std::max(ranges[r], pre_comm_si);
         const int last  = std::min(ranges[r+1], pre_comm_ei);
         heun_gradient(first, last);
      }

      //------------------------------------------
      // Complete second halo swap
      //------------------------------------------
      vmpi::mpi_complete_halo_swap();

      //------------------------------------------
      // Recalculate spin dependent fields (boundary)
      //------------------------------------------

      for(size_t r = 0; r < ranges.size(); r += 2){
         const int first = std::max(ranges[r], post_comm_si);
         const int last  = std::min(ranges[r+1], post_comm_ei);
         if(first < last) sim::calculate_spin_fields(first, last);
      }

      //----------------------------------------
      // Calculate Heun Gradients (boundary)
      //----------------------------------------

      for(size_t r = 0; r < ranges.size(); r += 2){
         const int first = std::max(ranges[r], post_comm_si);
         const int last  = std::min(ranges[r+1], post_comm_ei);
         heun_gradient(first, last);
      }

      //----------------------------------------
      // Calculate Heun Step
      //----------------------------------------

      for(size_t r = 0; r < ranges.size(); r += 2){
         const int first = std::max(ranges[r], pre_comm_si);
         const int last  = std::min(ranges[r+1], post_comm_ei);
         heun_step(first, last);
      }

   // Swap timers compute -> wait
   vmpi::TotalComputeTime+=vmpi::SwapTimer(vmpi::ComputeTime, vmpi::WaitTime);

   // Wait for other processors
   vmpi::barrier();

   // Swap timers wait -> compute
   vmpi::TotalWaitTime+=vmpi::SwapTimer(vmpi::WaitTime, vmpi::ComputeTime);

   return EXIT_SUCCESS;
}

} // end of internal namespace
} // end of integrate namespace
#endif
