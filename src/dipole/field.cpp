//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Andrea Meo and Richard F L Evans 2016. All rights reserved.
//
//------------------------------------------------------------------------------
//

// C++ standard library headers
#include <cmath>
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <sstream>
#include <vector>
#include <string>

// Vampire headers
#include "dipole.hpp"
#include "gpu.hpp"
#include "vmpi.hpp"
#include "cells.hpp"
#include "vio.hpp"
#include "errors.hpp"
#include "vutil.hpp"

// dipole module headers
#include "internal.hpp"
#include "material.hpp"
#include "../hierarchical/internal.hpp"
#include "hierarchical.hpp"


namespace dipole{

   namespace internal{
      void calculate_macrocell_dipole_field();

      // Human-readable name for the active solver, for scaling-study log output
      const char* dipole_solver_name(){
         switch (dipole::internal::solver){
            case dipole::internal::macrocell:   return "macrocell";
            case dipole::internal::tensor:      return "tensor";
            case dipole::internal::atomistic:   return "atomistic";
            case dipole::internal::hierarchical:return "hierarchical";
            case dipole::internal::fft:         return "fft";
            case dipole::internal::atomisticfft:return "atomisticfft";
            default:                            return "unknown";
         }
      }
   }

   //-----------------------------------------------------------------------------
   // Function for updating atomic B-field and Hd-field
   //-----------------------------------------------------------------------------
   void calculate_field(const uint64_t sim_time,
                        std::vector <double>& x_spin_array, // atomic spin directions
                        std::vector <double>& y_spin_array,
                        std::vector <double>& z_spin_array,
                        std::vector <double>& m_spin_array, // atomic spin moment
                        std::vector < bool >& magnetic){ // is magnetic

      // return if dipole field not enabled
      if(!dipole::activated) return;

      // prevent double calculation for split integration (MPI)
      if(dipole::internal::update_time != static_cast<int>(sim_time)){

         // Check if update required
         if(sim_time%dipole::update_rate == 0){

            //if updated record last time at update
            dipole::internal::update_time = sim_time;

            // // for gpu acceleration, transfer spin positions now (does nothing for serial)
            // gpu::transfer_spin_positions_from_gpu_to_cpu();

            // Time each recalculation if requested (dipole:output-timings): barrier first so that slow
            // processes do not make fast ones look slow, then report the slowest process's time
            if(dipole::internal::output_timings) vmpi::barrier();
            vutil::vtimer_t dipole_scaling_timer;
            dipole_scaling_timer.start();

            switch (dipole::internal::solver){

               case dipole::internal::macrocell:
                  dipole::internal::calculate_macrocell_dipole_field();
                  break;

               case dipole::internal::tensor:
                  dipole::internal::calculate_macrocell_dipole_field();
                  break;

               case dipole::internal::atomistic:
                  // with GPU acceleration the GPU holds the spins and calculates the field there
                  if(gpu::acceleration) gpu::update_dipolar_fields();
                  else dipole::internal::calculate_atomistic_dipole_field(x_spin_array, y_spin_array, z_spin_array);
                  break;

               case dipole::internal::hierarchical:
                  hierarchical::update(x_spin_array, y_spin_array, z_spin_array, m_spin_array, magnetic);
                  break;

               case dipole::internal::fft:
                  dipole::internal::update_field_fft();
                  break;

               case dipole::internal::atomisticfft:
                  // with GPU acceleration the GPU holds the spins and calculates the field there
                  if(gpu::acceleration) gpu::update_dipolar_fields();
                  else dipole::internal::atomistic_fft::update_field_atomistic_fft(x_spin_array, y_spin_array, z_spin_array);
                  break;


            }

            // // for gpu acceleration, transfer calculated fields now (does nothing for serial)
            // gpu::transfer_dipole_fields_from_cpu_to_gpu();
            // // for gpu acceleration, transfer calculated cells dipolar fields now (does nothing for serial)
            // gpu::transfer_dipole_cells_fields_from_gpu_to_cpu();

            dipole_scaling_timer.stop();
            if(dipole::internal::output_timings){
               const double max_time = vmpi::reduce_max(dipole_scaling_timer.elapsed_time());
               // time of each phase of the update (hierarchical solver only, collective)
               const std::string phases = dipole::internal::solver == dipole::internal::hierarchical ? hierarchical::update_phase_times() : "";
               if(vmpi::master){
                  std::ostringstream line;
                  line << "DIPOLE_SCALING UPDATE solver=" << dipole::internal::dipole_solver_name()
                       << " nprocs=" << vmpi::num_processors
                       << " sim_time=" << sim_time
                       << " update_time_s=" << max_time << phases;
                  std::cout << line.str() << std::endl;
                  zlog << zTs() << line.str() << std::endl;
               }
            }

            // If enabled, output atomistic dipole fields (with GPU acceleration copied back to the host
            // with the spins first)
            if(dipole::internal::output_atomistic_dipole_field){
               if(gpu::acceleration) gpu::transfer_spin_positions_from_gpu_to_cpu();
               dipole::internal::output_atomistic_dipole_fields();
            }

            // Output cell dipole fields for the atomistic solver (the cell solvers output them in their update)
            if(dipole::internal::solver == dipole::internal::atomistic) dipole::output_dipole_fields();

         } // End of check for update rate
      } // end of check for update time

      return;

   }

   //-----------------------------------------------------------------------------
   // Function to make the cell fields of all cells available on all processes.
   // Each process calculates the field of its local cells (the cells holding
   // its atoms), so cells spanning processes are calculated on each of them
   // with identical results. Other cells are set to the lowest double, the
   // maximum taken over all processes, and cells no process holds set to zero.
   //-----------------------------------------------------------------------------
   void gather_cell_fields(){

      #ifdef MPICF
         const double unset = std::numeric_limits<double>::lowest();
         std::vector<bool> local(dipole::cells_field_array_x.size(), false);
         for(int lc = 0; lc < cells::num_local_cells; lc++) local[cells::cell_id_array[lc]] = true;
         for(size_t i = 0; i < local.size(); i++){
            if(!local[i]){
               dipole::cells_field_array_x[i] = unset;
               dipole::cells_field_array_y[i] = unset;
               dipole::cells_field_array_z[i] = unset;
            }
         }
         MPI_Allreduce(MPI_IN_PLACE, &dipole::cells_field_array_x[0], dipole::cells_field_array_x.size(), MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
         MPI_Allreduce(MPI_IN_PLACE, &dipole::cells_field_array_y[0], dipole::cells_field_array_y.size(), MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
         MPI_Allreduce(MPI_IN_PLACE, &dipole::cells_field_array_z[0], dipole::cells_field_array_z.size(), MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
         for(size_t i = 0; i < local.size(); i++){
            if(dipole::cells_field_array_x[i] == unset) dipole::cells_field_array_x[i] = 0.0;
            if(dipole::cells_field_array_y[i] == unset) dipole::cells_field_array_y[i] = 0.0;
            if(dipole::cells_field_array_z[i] == unset) dipole::cells_field_array_z[i] = 0.0;
         }
      #endif

      return;

   }

   namespace internal{

      //------------------------------------------------------------------------------------------------------
      // Function to copy the cell fields (B and mu_0 H) of the cell solvers to the atoms in each cell
      //------------------------------------------------------------------------------------------------------
      void copy_cell_fields_to_atoms(){

         // For MPI version, only add local atoms
         #ifdef MPICF
            const int num_local_atoms = vmpi::num_core_atoms+vmpi::num_bdry_atoms;
         #else
            const int num_local_atoms = dipole::internal::num_atoms;
         #endif

         // Update Atomistic Dipolar Field and Demag Field Array
         for(int atom=0;atom<num_local_atoms;atom++){

            const int cell = dipole::internal::atom_cell_id_array[atom];

            int type = dipole::internal::atom_type_array[atom];

            // non-magnetic sensor atoms (dipole:non-magnetic-sensors) sample the field of their cell. They lie
            // outside the magnetic material, so they take mu_0 H = B - mu_0 M of the cell (equal to B in cells
            // without magnetic atoms), not B, which includes the magnetisation of the cell's magnetic atoms
            if(mp::material[type].non_magnetic != 0){
               if(cells::probe_non_magnetic_cells){
                  dipole::atom_dipolar_field_array_x[atom] = dipole::cells_mu0Hd_field_array_x[cell];
                  dipole::atom_dipolar_field_array_y[atom] = dipole::cells_mu0Hd_field_array_y[cell];
                  dipole::atom_dipolar_field_array_z[atom] = dipole::cells_mu0Hd_field_array_z[cell];
                  dipole::atom_mu0demag_field_array_x[atom] = dipole::cells_mu0Hd_field_array_x[cell];
                  dipole::atom_mu0demag_field_array_y[atom] = dipole::cells_mu0Hd_field_array_y[cell];
                  dipole::atom_mu0demag_field_array_z[atom] = dipole::cells_mu0Hd_field_array_z[cell];
               }
            }
            else if(dipole::internal::cells_num_atoms_in_cell[cell]>0){

               // Copy B-field from macrocell to atomistic spin
               dipole::atom_dipolar_field_array_x[atom] = dipole::cells_field_array_x[cell];
               dipole::atom_dipolar_field_array_y[atom] = dipole::cells_field_array_y[cell];
               dipole::atom_dipolar_field_array_z[atom] = dipole::cells_field_array_z[cell];

               // Unroll Hdemag field
               dipole::atom_mu0demag_field_array_x[atom] = dipole::cells_mu0Hd_field_array_x[cell];
               dipole::atom_mu0demag_field_array_y[atom] = dipole::cells_mu0Hd_field_array_y[cell];
               dipole::atom_mu0demag_field_array_z[atom] = dipole::cells_mu0Hd_field_array_z[cell];

            }
         }

         return;

      }

      void calculate_macrocell_dipole_field(){
         // instantiate timer of cells::mag() function
         //vutil::vtimer_t timer;
         // start timer
         //timer.start();

         // update cell magnetisations
         cells::mag();

         // end timer
         //timer.stop();
         // return bandwidth
         //double update_time = timer.elapsed_time();

         //zlog << zTs() << "Calculation cells magnetisation complete. Time taken: " << update_time << "s."<< std::endl;

         // recalculate dipole fields
         dipole::internal::update_field();

         // copy the cell fields to the atoms
         copy_cell_fields_to_atoms();

         return;

      } // end of function

} // end of internal namespace

} // end of dipole namespace
