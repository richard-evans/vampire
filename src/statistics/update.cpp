//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Richard F L Evans 2022. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//

// C++ standard library headers
#include <algorithm>

// Vampire headers
#include "atoms.hpp"
#include "gpu.hpp"
#include "sim.hpp"
#include "sld.hpp"
#include "stats.hpp"
#include "vmpi.hpp"

// statistics module headers
#include "internal.hpp"

namespace stats{

   namespace{

      //-----------------------------------------------------------------------------
      // Flags indicating halo spins and fields have been updated for the current
      // statistics pass
      //-----------------------------------------------------------------------------
      bool halo_updated   = false;
      bool fields_updated = false;

      //---------------------------------------------------------------------------------------------------
      // Function to copy the current spins of boundary atoms on other processors into the halo of this
      // processor, at most once per statistics pass. The integrators only update the halo at the start of
      // each time step, so after a step the halo holds old spins and any statistic that sums over
      // neighbours (energies, fields) is wrong across processor boundaries. The swap is a blocking
      // communication, so it is done only for statistics that need it. Must be called by all processors.
      //---------------------------------------------------------------------------------------------------
      void update_halo(){

         if(halo_updated) return;

         #ifdef MPICF
            vmpi::mpi_init_halo_swap();
            vmpi::mpi_complete_halo_swap();
         #endif

         halo_updated = true;

         return;

      }

   } // end of anonymous namespace

   //------------------------------------------------------------------------------------------------------
   // Function to recalculate the effective field (tesla) acting on each spin for the current spin
   // configuration and time, so that S and H are always consistent regardless of integrator (the field
   // left over from the integrator is either at an intermediate step (LLG) or never calculated (MC)).
   //
   // Spin-only : spin dependent fields (exchange, anisotropy, ...) plus external fields (applied,
   //             dipolar, ...) excluding thermal fields, which would consume random numbers.
   // SLD       : spin fields from sld::compute_fields, which already include the applied field.
   //
   // Fields are written to the global atoms:: field arrays, which all integrators recalculate at the
   // start of each time step. Fields are only calculated once per statistics pass.
   //------------------------------------------------------------------------------------------------------
   void update_fields(){

      if(fields_updated) return;

      // Update halo spins so that fields on boundary atoms are calculated from current spins
      update_halo();

      if(sld::enabled){

         std::fill(atoms::x_total_spin_field_array.begin(), atoms::x_total_spin_field_array.end(), 0.0);
         std::fill(atoms::y_total_spin_field_array.begin(), atoms::y_total_spin_field_array.end(), 0.0);
         std::fill(atoms::z_total_spin_field_array.begin(), atoms::z_total_spin_field_array.end(), 0.0);

         std::fill(atoms::x_total_spin_forces_array.begin(), atoms::x_total_spin_forces_array.end(), 0.0);
         std::fill(atoms::y_total_spin_forces_array.begin(), atoms::y_total_spin_forces_array.end(), 0.0);
         std::fill(atoms::z_total_spin_forces_array.begin(), atoms::z_total_spin_forces_array.end(), 0.0);

         sld::compute_fields(0, // first atom for exchange interactions to be calculated
                             stats::num_atoms, // last +1 atom to be calculated
                             atoms::neighbour_list_start_index,
                             atoms::neighbour_list_end_index,
                             atoms::type_array, // type for atom
                             atoms::neighbour_list_array, // list of interactions between atoms
                             atoms::x_coord_array,
                             atoms::y_coord_array,
                             atoms::z_coord_array,
                             atoms::x_spin_array,
                             atoms::y_spin_array,
                             atoms::z_spin_array,
                             atoms::x_total_spin_forces_array,
                             atoms::y_total_spin_forces_array,
                             atoms::z_total_spin_forces_array,
                             atoms::x_total_spin_field_array,
                             atoms::y_total_spin_field_array,
                             atoms::z_total_spin_field_array);

      }
      else{
         sim::calculate_spin_fields(0, stats::num_atoms);
         sim::calculate_deterministic_external_fields(0, stats::num_atoms);
      }

      fields_updated = true;

      return;

   }

   //-----------------------------------------------------------------------------
   // Shared variables used for statistics calculation
   //-----------------------------------------------------------------------------
   namespace internal{

      //------------------------------------------------------------------------------------------------------
      // Function to update required statistics classes
      //------------------------------------------------------------------------------------------------------
      void update(const std::vector<double>& sx, // spin unit vector
                  const std::vector<double>& sy,
                  const std::vector<double>& sz,
                  const std::vector<double>& bxs, // spin fields
                  const std::vector<double>& bys,
                  const std::vector<double>& bzs,
                  const std::vector<double>& bxe, // external fields
                  const std::vector<double>& bye,
                  const std::vector<double>& bze,
                  const std::vector<double>& mm,
                  const std::vector<int>& mat,
                  const double temperature
               ){

         // new statistics pass, so halo spins and fields need updating for current spins if required
         halo_updated   = false;
         fields_updated = false;

         // Check for GPU acceleration and update statistics on device
         if(gpu::acceleration){
            gpu::stats::update();
         }
         else{

            // energies sum over neighbours, so need current halo spins with MPI
            if(stats::calculate_system_energy     || stats::calculate_grain_energy     || stats::calculate_material_energy ||
               stats::calculate_system_sld_energy || stats::calculate_grain_sld_energy || stats::calculate_material_sld_energy){
               update_halo();
            }

            // update energy statistics
            if(stats::calculate_system_energy)                 stats::system_energy.calculate(sx, sy, sz, mm, mat, temperature);
            if(stats::calculate_grain_energy)                  stats::grain_energy.calculate(sx, sy, sz, mm, mat, temperature);
            if(stats::calculate_material_energy)               stats::material_energy.calculate(sx, sy, sz, mm, mat, temperature);

            // update sld energy statistics
            if(stats::calculate_system_sld_energy)             stats::system_sld_energy.calculate(sx, sy, sz, mm, mat, temperature);
            if(stats::calculate_grain_sld_energy)              stats::grain_sld_energy.calculate(sx, sy, sz, mm, mat, temperature);
            if(stats::calculate_material_sld_energy)           stats::material_sld_energy.calculate(sx, sy, sz, mm, mat, temperature);

            // update magnetization statistics
            if(stats::calculate_system_magnetization)          stats::system_magnetization.calculate_magnetization(sx,sy,sz,mm);
            if(stats::calculate_grain_magnetization)           stats::grain_magnetization.calculate_magnetization(sx,sy,sz,mm);
            if(stats::calculate_material_magnetization)        stats::material_magnetization.calculate_magnetization(sx,sy,sz,mm);
            if(stats::calculate_material_grain_magnetization)  stats::material_grain_magnetization.calculate_magnetization(sx,sy,sz,mm);
            if(stats::calculate_height_magnetization)          stats::height_magnetization.calculate_magnetization(sx,sy,sz,mm);
            if(stats::calculate_material_height_magnetization) stats::material_height_magnetization.calculate_magnetization(sx,sy,sz,mm);
            if(stats::calculate_material_grain_height_magnetization) stats::material_grain_height_magnetization.calculate_magnetization(sx,sy,sz,mm);

            // update torque statistics
            if(stats::calculate_system_torque)          stats::system_torque.calculate_torque(sx,sy,sz,bxs,bys,bzs,bxe,bye,bze,mm);
            if(stats::calculate_grain_torque)           stats::grain_torque.calculate_torque(sx,sy,sz,bxs,bys,bzs,bxe,bye,bze,mm);
            if(stats::calculate_material_torque)        stats::material_torque.calculate_torque(sx,sy,sz,bxs,bys,bzs,bxe,bye,bze,mm);

            // update spin temp
            if(stats::calculate_system_spin_temp)          stats::system_spin_temp.calculate_spin_temp(sx,sy,sz,bxs,bys,bzs,bxe,bye,bze,mm);
            if(stats::calculate_grain_spin_temp)           stats::grain_spin_temp.calculate_spin_temp(sx,sy,sz,bxs,bys,bzs,bxe,bye,bze,mm);
            if(stats::calculate_material_spin_temp)        stats::material_spin_temp.calculate_spin_temp(sx,sy,sz,bxs,bys,bzs,bxe,bye,bze,mm);

            // update lattice temp
            if(stats::calculate_system_lattice_temp)          stats::system_lattice_temp.calculate_lattice_temp(sx,sy,sz);
            if(stats::calculate_grain_lattice_temp)           stats::grain_lattice_temp.calculate_lattice_temp(sx,sy,sz);
            if(stats::calculate_material_lattice_temp)        stats::material_lattice_temp.calculate_lattice_temp(sx,sy,sz);

            // update specific heat statistics
            if(stats::calculate_system_specific_heat)         stats::system_specific_heat.calculate(stats::system_energy.get_total_energy());
            if(stats::calculate_grain_specific_heat)          stats::grain_specific_heat.calculate(stats::grain_energy.get_total_energy());
            if(stats::calculate_material_specific_heat)       stats::material_specific_heat.calculate(stats::material_energy.get_total_energy());

            // standard deviation in time-step
            if(stats::calculate_material_standard_deviation)  stats::material_standard_deviation.update(stats::system_magnetization.get_magnetization());

            // update susceptibility statistics
            if(stats::calculate_system_susceptibility)        stats::system_susceptibility.calculate(stats::system_magnetization.get_magnetization());
            if(stats::calculate_grain_susceptibility)         stats::grain_susceptibility.calculate(stats::grain_magnetization.get_magnetization());
            if(stats::calculate_material_susceptibility)      stats::material_susceptibility.calculate(stats::material_magnetization.get_magnetization());

            // update spin length statistics
            if(stats::calculate_system_spin_length)           stats::system_spin_length.calculate_spin_length(sx,sy,sz);
            if(stats::calculate_material_spin_length)         stats::material_spin_length.calculate_spin_length(sx,sy,sz);
            if(stats::calculate_height_spin_length)           stats::height_spin_length.calculate_spin_length(sx,sy,sz);

            // update binder cumulant statistics
            if(stats::calculate_system_binder_cumulant)         stats::system_binder_cumulant.calculate(stats::system_magnetization.get_magnetization());
            if(stats::calculate_material_binder_cumulant)       stats::material_binder_cumulant.calculate(stats::material_magnetization.get_magnetization());

            // update per-spin geofencing statistics
            if(stats::calculate_cubic_per_spin_geofencing)      stats::internal::update_per_spin_geofencing(stats::cubic_geofencing, sx, sy, sz);
            if(stats::calculate_uniaxial_per_spin_geofencing)   stats::internal::update_per_spin_geofencing(stats::uniaxial_geofencing, sx, sy, sz);

         }

         return;

      }

   } // end of internal namespace

   //------------------------------------------------------------------------------------------------------
   // Wrapper function to update required statistics classes
   //------------------------------------------------------------------------------------------------------
   void update(){

      // call actual function, picking up arguments directly from namespace header files
      stats::internal::update(atoms::x_spin_array,                   atoms::y_spin_array,                 atoms::z_spin_array,
                              atoms::x_total_spin_field_array,     atoms::y_total_spin_field_array,    atoms::z_total_spin_field_array,
                              atoms::x_total_external_field_array, atoms::y_total_external_field_array, atoms::z_total_external_field_array,
                              atoms::m_spin_array,                   atoms::type_array,                   sim::temperature);

      return;

   }


} // end of stats namespace
