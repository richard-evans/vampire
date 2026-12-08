//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Andrea Meo and Richard F L Evans 2016. All rights reserved.
//
//------------------------------------------------------------------------------
//

// C standard library headers
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <sstream>

// Vampire headers
#include "cells.hpp"
#include "dipole.hpp"
#include "errors.hpp"
#include "gpu.hpp"
#include "material.hpp"
#include "vio.hpp"
#include "vmpi.hpp"
#include "vutil.hpp"
#include "hierarchical.hpp"

// dipole module headers
#include "internal.hpp"

namespace dipole{

   //----------------------------------------------------------------------------
   // Function to initialize dipole module
   //----------------------------------------------------------------------------
   void initialize(const int cells_num_atoms_in_unit_cell,
                  int cells_num_cells, /// number of macrocells
                  int cells_num_local_cells, /// number of local macrocells
                  const double cells_macro_cell_size,
                  std::vector <int>& cells_local_cell_array,
                  std::vector <int>& cells_num_atoms_in_cell, /// number of atoms in each cell
                  std::vector <int>& cells_num_atoms_in_cell_global, /// number of atoms in each cell
                  std::vector < std::vector <int> >& cells_index_atoms_array,
                  std::vector<double>& cells_volume_array,
                  std::vector<double>& cells_pos_and_mom_array, // array to store positions and moment of cells
                  std::vector < std::vector <double> >& cells_atom_in_cell_coords_array_x,
                  std::vector < std::vector <double> >& cells_atom_in_cell_coords_array_y,
                  std::vector < std::vector <double> >& cells_atom_in_cell_coords_array_z,
                  std::vector<int>& atom_type_array,
                  std::vector<int>& atom_cell_id_array,
                  std::vector<double>& atom_coords_x, //atomic coordinates
                  std::vector<double>& atom_coords_y,
                  std::vector<double>& atom_coords_z,
                  std::vector<double>& x_spin_array, // atomic spin directions
                  std::vector<double>& y_spin_array,
                  std::vector<double>& z_spin_array,
                  std::vector<double>& atom_moments, // atomic magnetic moments
                  std::vector<bool>& magnetic, // bool for magnetic atoms
                  int num_atoms
            ){

      //-------------------------------------------------------------------------------------
      // Check for dipole calculation enabled, if not do nothing
      //-------------------------------------------------------------------------------------
      if(!dipole::activated) return;

      // check for prior initialisation
      if(dipole::internal::initialised){
         zlog << zTs() << "Warning: Dipole field calculation already initialised. Continuing." << std::endl;
         return;
      }

      //-------------------------------------------------------------------------------------
      // Set const for functions
      //-------------------------------------------------------------------------------------

      dipole::internal::num_atoms                  = num_atoms;
      dipole::internal::atom_type_array            = atom_type_array;
      dipole::internal::atom_cell_id_array         = atom_cell_id_array;

      dipole::internal::cells_num_cells            = cells_num_cells;
      dipole::internal::cells_num_local_cells      = cells_num_local_cells;
      dipole::internal::cells_local_cell_array     = cells_local_cell_array;
      // copies of the cell counts and volumes over every cell; the hierarchical solver reads the shared cell arrays
      if(dipole::internal::solver != dipole::internal::hierarchical){
         dipole::internal::cells_num_atoms_in_cell    = cells_num_atoms_in_cell;
         dipole::internal::cells_volume_array         = cells_volume_array;
      }

      // the macrocell solver reorders the cell positions and moments in parallel, so it needs its own copy;
      // the other solvers read the caller's array
      if(dipole::internal::solver == dipole::internal::macrocell) dipole::internal::cells_pos_and_mom_array = cells_pos_and_mom_array;

      //----------------------------------------------------------
      // initialise dipole solver
      //----------------------------------------------------------

      // Time the build phase (tensor construction / hierarchical tree build) and its memory footprint, if
      // requested (dipole:output-timings). The barrier makes all processes start the clock together.
      vmpi::memory_checkpoint("dipole_build_start");
      if(dipole::internal::output_timings) vmpi::barrier();
      const double dipole_scaling_mem_before_kb = vutil::peak_memory_usage_kb();
      vutil::vtimer_t dipole_scaling_build_timer;
      dipole_scaling_build_timer.start();

      // The atomistic solvers resolve the field of each atom, which changes on the time scale of atomic
      // precession, so by default they update the field every step (the cell solvers every 100 steps)
      if(!dipole::internal::update_rate_set && (dipole::internal::solver == dipole::internal::atomistic ||
                                                dipole::internal::solver == dipole::internal::atomisticfft)){
         dipole::update_rate = 1;
         zlog << zTs() << "Dipole field update rate set to 1 (every step), the default for the atomistic dipole solvers" << std::endl;
      }

      // cells:probe-non-magnetic-cells (the older name) also makes the non-magnetic atoms sensors
      if(cells::probe_non_magnetic_cells) dipole::internal::non_magnetic_sensors = true;

      if(dipole::internal::on_the_fly_tensors && dipole::internal::solver != dipole::internal::tensor){
         err::fatal("Error - dipole:on-the-fly-tensors is only available with dipole:solver = tensor.");
      }

      switch (dipole::internal::solver){

         case dipole::internal::macrocell:
            std::cout     << "Initialising dipole field calculation using macrocell solver" << std::endl;
            zlog << zTs() << "Initialising dipole field calculation using macrocell solver" << std::endl;
            internal::output_dipole_solver_mem_info(dipole::internal::cells_num_cells, dipole::internal::cells_num_local_cells);
            dipole::internal::allocate_memory(cells_num_local_cells, cells_num_cells);
            dipole::internal::initialize_macrocell_solver(cells_num_atoms_in_unit_cell, dipole::internal::cells_num_cells, dipole::internal::cells_num_local_cells, cells_macro_cell_size, dipole::internal::cells_local_cell_array,
                                                       dipole::internal::cells_num_atoms_in_cell, cells_num_atoms_in_cell_global, cells_index_atoms_array, dipole::internal::cells_volume_array, dipole::internal::cells_pos_and_mom_array,
                                                       cells_atom_in_cell_coords_array_x, cells_atom_in_cell_coords_array_y, cells_atom_in_cell_coords_array_z,
                                                       dipole::internal::atom_type_array, dipole::internal::atom_cell_id_array, atom_coords_x, atom_coords_y, atom_coords_z, dipole::internal::num_atoms);
            break;

         case dipole::internal::tensor:
            std::cout     << "Initialising dipole field calculation using tensor solver" << std::endl;
            zlog << zTs() << "Initialising dipole field calculation using tensor solver" << std::endl;
            if(dipole::internal::on_the_fly_tensors){
               // one tensor row, recomputed for each local cell at every field update
               zlog << zTs() << "Computing dipole tensors at every field update (dipole:on-the-fly-tensors): memory for one row of " << dipole::internal::cells_num_cells << " cells" << std::endl;
               dipole::internal::allocate_memory(std::min(cells_num_local_cells, 1), cells_num_cells);
            }
            else{
               internal::output_dipole_solver_mem_info(dipole::internal::cells_num_cells, dipole::internal::cells_num_local_cells);
               internal::check_tensor_solver_memory(dipole::internal::cells_num_cells, dipole::internal::cells_num_local_cells);
               dipole::internal::allocate_memory(cells_num_local_cells, cells_num_cells);
            }
            dipole::internal::initialize_tensor_solver(cells_num_atoms_in_unit_cell, dipole::internal::cells_num_cells, dipole::internal::cells_num_local_cells, cells_macro_cell_size, dipole::internal::cells_local_cell_array,
                                                       dipole::internal::cells_num_atoms_in_cell, cells_num_atoms_in_cell_global, cells_index_atoms_array, dipole::internal::cells_volume_array, cells_pos_and_mom_array,
                                                       cells_atom_in_cell_coords_array_x, cells_atom_in_cell_coords_array_y, cells_atom_in_cell_coords_array_z,
                                                       dipole::internal::atom_type_array, dipole::internal::atom_cell_id_array, atom_coords_x, atom_coords_y, atom_coords_z, dipole::internal::num_atoms);
            break;

         case dipole::internal::atomistic:
            std::cout     << "Initialising dipole field calculation using atomistic solver" << std::endl;
            zlog << zTs() << "Initialising dipole field calculation using atomistic solver" << std::endl;
            dipole::internal::initialize_atomistic_solver(num_atoms, atom_coords_x, atom_coords_y, atom_coords_z, atom_moments, atom_type_array);
            break;

         case dipole::internal::hierarchical:
            std::cout     << "Initialising dipole field calculation using hierarchical solver" << std::endl;
            zlog << zTs() << "Initialising dipole field calculation using hierarchical solver" << std::endl;
            hierarchical::initialize(cs::system_dimensions[0], cs::system_dimensions[1], cs::system_dimensions[2], atom_coords_x, atom_coords_y, atom_coords_z, dipole::internal::num_atoms);
            break;

         case dipole::internal::fft:
            std::cout     << "Initialising dipole field calculation using FFT solver" << std::endl;
            zlog << zTs() << "Initialising dipole field calculation using FFT solver" << std::endl;
            dipole::internal::initialize_fft_solver(dipole::internal::cells_num_local_cells, dipole::internal::cells_local_cell_array,
                                                    dipole::internal::cells_num_atoms_in_cell, cells_num_atoms_in_cell_global, cells_index_atoms_array,
                                                    atom_coords_x, atom_coords_y, atom_coords_z);
            break;

        case dipole::internal::atomisticfft:
            std::cout     << "Initialising dipole field calculation using atomistic FFT solver" << std::endl;
            zlog << zTs() << "Initialising dipole field calculation using atomistic FFT solver" << std::endl;
            dipole::internal::atomistic_fft::initialize_atomistic_fft_solver();
            break;


      }

      // Report the build time and memory footprint of the solver (collective), if requested
      if(dipole::internal::output_timings){
         vmpi::barrier();
         dipole_scaling_build_timer.stop();
         const double build_time = dipole_scaling_build_timer.elapsed_time();
         const double mem_local_kb = vutil::peak_memory_usage_kb() - dipole_scaling_mem_before_kb;
         const double mem_total_kb = vmpi::reduce_sum(mem_local_kb);
         const double mem_max_kb = vmpi::reduce_max(mem_local_kb);
         // memory held after initialisation counting shared memory once per region (Linux only, -1 elsewhere)
         const double pss_local_kb = vutil::proportional_memory_usage_kb();
         const double pss_total_kb = vmpi::reduce_sum(pss_local_kb);
         const double pss_max_kb = vmpi::reduce_max(pss_local_kb);
         // sum of the local (core and halo) atoms of each process, so slightly more than the number of atoms
         const uint64_t total_atoms = vmpi::reduce_sum(static_cast<uint64_t>(dipole::internal::num_atoms));
         if(vmpi::master){
            std::ostringstream line;
            line << "DIPOLE_SCALING BUILD solver=" << dipole::internal::dipole_solver_name()
                 << " nprocs=" << vmpi::num_processors
                 << " cells=" << dipole::internal::cells_num_cells
                 << " atoms=" << total_atoms
                 << " build_time_s=" << build_time
                 << " mem_total_kb=" << mem_total_kb
                 << " mem_max_rank_kb=" << mem_max_kb
                 << " pss_total_kb=" << pss_total_kb
                 << " pss_max_rank_kb=" << pss_max_kb;
            std::cout << line.str() << std::endl;
            zlog << zTs() << line.str() << std::endl;
         }
      }

      // If enabled, output atomic coordinates and moments for the atomistic dipole field output
      if(dipole::internal::output_atomistic_dipole_field){
         // Zero all moments for non-magnetic materials by using copy of moments array
         std::vector<double> moments_array_copy = atom_moments;
         const int num_local_atoms = vmpi::num_core_atoms + vmpi::num_bdry_atoms;
         for(int atom = 0; atom < num_local_atoms; atom++){
            if(mp::material[atom_type_array[atom]].non_magnetic != 0) moments_array_copy[atom] = 0.0;
         }
         dipole::internal::output_atomistic_coordinates(num_atoms, atom_coords_x, atom_coords_y, atom_coords_z, moments_array_copy);
      }

      // Set initialised flag
      dipole::internal::initialised=true;

      // Initialise dipole on GPU if CUDA is active
      #ifdef CUDA
         gpu::initialize_dipole();
      #endif

      //------------------------------------------------------------------------
      // Precalculate dipole field and time for performance
      //------------------------------------------------------------------------

      // instantiate timer
      vutil::vtimer_t timer;

      // hold parallel calculation until all processors have completed initialization
      // to ensure an accurate reading
      vmpi::barrier();

      // start timer
      timer.start();

      // now calculate fields at zero time
      dipole::calculate_field(0, x_spin_array, y_spin_array, z_spin_array, atom_moments, magnetic);

      // hold parallel calculation until all processors have completed the update
      vmpi::barrier();


      // stop timer
      timer.stop();

      zlog << zTs() << "Time required for dipole update: " << timer.elapsed_time() << " s." << std::endl;

      //--------------------------------------------------------------------------------------------------
      // Calculate gloabl demagnetizing factor from dipole tensors
      //--------------------------------------------------------------------------------------------------
      //
      //
      //--------------------------------------------------------------------------------------------------

      // The demagnetisation tensor is calculated (and logged) for the macrocell solver only: for the other
      // solvers it would need an array over every cell on every process.
      if (dipole::internal::solver == dipole::internal::macrocell){

         // Output informative message to log file
         zlog << zTs() << "Outputting dipole matrix " << std::endl;

         // Output Demag tensor only if first step of simulation since depending only on shape
         std::vector<double> N_tensor_array(6*dipole::internal::cells_num_cells,0.0);


      //if (dipole::internal::solver == dipole::internal::hierarchical){

               //Every cpus print to check dipolar matrix inter term
               // RFLE - currently commented out as caused a sagfault and not that important
         /*for(int lc=0; lc<dipole::internal::cells_num_local_cells; lc++){


            // get id of cell
            int i = cells::cell_id_array[lc];

            // if local cell contains atoms
            if(cells_num_atoms_in_cell[i]>0){

               // loop over all neighbours for cell
               const int start = ha::interaction_list_start_index[lc];
               const int end = ha::interaction_list_end_index[lc];
            //std::cout << lc << "\t" << i << "\t" << start << '\t' << end << "\t" << end -start << std::endl;
            //   std::cout <<"cell\t" << cell_i <<  "\t" << lc <<  "\tdone! [ " << timer.elapsed_time() << " s ]" << std::endl;

               for(int interaction_no = start; interaction_no<end; interaction_no++){
                  int j = ha::interaction_list[interaction_no];
                  //if(dipole::internal::cells_num_atoms_in_cell[j]>0){

                     // To obtain dipolar matrix free of units, multiply tensor by "factor"
                     //const double Vatomic = dipole::internal::cells_volume_array[j]/double(dipole::internal::cells_num_atoms_in_cell[j]);
                     const double factor = double(cells_num_atoms_in_cell[j]) * double(cells_num_atoms_in_cell[i]);

                     N_tensor_array[6*i+0] +=  factor*(ha::rij_tensor_xx[interaction_no]);
                     N_tensor_array[6*i+1] +=  factor*(ha::rij_tensor_xy[interaction_no]);
                     N_tensor_array[6*i+2] +=  factor*(ha::rij_tensor_xz[interaction_no]);
                     N_tensor_array[6*i+3] +=  factor*(ha::rij_tensor_yy[interaction_no]);
                     N_tensor_array[6*i+4] +=  factor*(ha::rij_tensor_yz[interaction_no]);
                     N_tensor_array[6*i+5] +=  factor*(ha::rij_tensor_zz[interaction_no]);

               }
            }
                  //   Print tensor: uncomment if you want to check the tensor components
                    // std::cout << "*----------------------------------*" << std::endl;
                    //  std::cout << "lc = " << lc << "\ti = " << i << "\tNat_cell_i = " << cells_num_atoms_in_cell[i]  << std::endl;
                    //  std::cout << N_tensor_array[6*i+0] << "\t" << N_tensor_array[6*i+1] << "\t" << N_tensor_array[6*i+2] << "\n";
                    //  std::cout << N_tensor_array[6*i+1] << "\t" << N_tensor_array[6*i+3] << "\t" << N_tensor_array[6*i+4] << "\n";
                    //  std::cout << N_tensor_array[6*i+2] << "\t" << N_tensor_array[6*i+4] << "\t" << N_tensor_array[6*i+5] << "\n";
                    //  std::cout << "*----------------------------------*" << std::endl;
                    // std::cout << std::endl;
         }*/

      //}


         // Every cpus print to check dipolar matrix inter term
         for(int lc=0; lc<dipole::internal::cells_num_local_cells; lc++){

            // get id of cell
            int i = cells::cell_id_array[lc];

            // if local cell contains atoms
            if(dipole::internal::cells_num_atoms_in_cell[i]>0){

               // loop over all neighbours for cell
               for(unsigned int j=0; j<dipole::internal::rij_tensor_xx[lc].size(); j++){
                  if(dipole::internal::cells_num_atoms_in_cell[j]>0){

                     // To obtain dipolar matrix free of units, multiply tensor by "factor"
                     //const double Vatomic = dipole::internal::cells_volume_array[j]/double(dipole::internal::cells_num_atoms_in_cell[j]);
                     const double factor = double(dipole::internal::cells_num_atoms_in_cell[j]) * double(dipole::internal::cells_num_atoms_in_cell[i]);

                     N_tensor_array[6*i+0] +=  factor*(dipole::internal::rij_tensor_xx[lc][j]);
                     N_tensor_array[6*i+1] +=  factor*(dipole::internal::rij_tensor_xy[lc][j]);
                     N_tensor_array[6*i+2] +=  factor*(dipole::internal::rij_tensor_xz[lc][j]);
                     N_tensor_array[6*i+3] +=  factor*(dipole::internal::rij_tensor_yy[lc][j]);
                     N_tensor_array[6*i+4] +=  factor*(dipole::internal::rij_tensor_yz[lc][j]);
                     N_tensor_array[6*i+5] +=  factor*(dipole::internal::rij_tensor_zz[lc][j]);

                  }
               }
            }
            // Print tensor: uncomment if you want to check the tensor components
            // std::cout << "*----------------------------------*" << std::endl;
            // std::cout << "lc = " << lc << "\ti = " << i << "\tNat_cell_i = " << dipole::internal::cells_num_atoms_in_cell[i]  << std::endl;
            // std::cout << N_tensor_array[6*i0] << "\t" << N_tensor_array[6*i1] << "\t" << N_tensor_array[6*i2] << "\n";
            // std::cout << N_tensor_array[6*i1] << "\t" << N_tensor_array[6*i3] << "\t" << N_tensor_array[6*i4] << "\n";
            // std::cout << N_tensor_array[6*i2] << "\t" << N_tensor_array[6*i4] << "\t" << N_tensor_array[6*i5] << "\n";
            // std::cout << "*----------------------------------*" << std::endl;
            // std::cout << std::endl;
         }


      // if vampire is running in parallel, all cpus send demag field to root proc
      #ifdef MPICF
         dipole::internal::send_cells_demag_factor(cells::cell_id_array,
                                                   N_tensor_array,
                                                   cells::num_local_cells
         );
         // Could potentially replace dipole::internal::send_cells_demag_factor() with MPI_Reduce and MPI_MAX op, but depends on implementation.
         // Leaving as-is for now
      #endif

      // Compute demag factor only on root process
      if (vmpi::my_rank == 0)
      {

         //int cells_non_zero = 0;          /// Counter for cells with atoms inside
         int num_atoms_magnetic = 0.0;   // Initialise tot num of magnetic atoms
         double Vtot = 0.0;               /// Initialise total volume of the system
         // Define and initialise Demag factor N tensor components
         double Nxx = 0.0;
         double Nxy = 0.0;
         double Nxz = 0.0;
         double Nyy = 0.0;
         double Nyz = 0.0;
         double Nzz = 0.0;

         // Calculate number of magnetic atoms and Vtot
         for(int i = 0; i < cells::num_cells; i++){
            if (dipole::internal::cells_num_atoms_in_cell[i] > 0){
               num_atoms_magnetic += dipole::internal::cells_num_atoms_in_cell[i];
               //cells_non_zero++;
            }
         }

      //   for(int lc=0; lc<dipole::internal::cells_num_local_cells; lc){
      //      int i = cells::cell_id_array[lc];
         for(int i=0; i<cells::num_cells; i++){
            if(dipole::internal::cells_num_atoms_in_cell[i]>0){
               // Calculate total volume summing over cells volume
               Vtot += dipole::internal::cells_volume_array[i]; // /double(dipole::internal::cells_num_atoms_in_cell[i]); //+= dipole::internal::cells_volume_array[i];
               // Calculate Demag tensor
               Nxx += N_tensor_array[6*i+0];
               Nxy += N_tensor_array[6*i+1];
               Nxz += N_tensor_array[6*i+2];
               Nyy += N_tensor_array[6*i+3];
               Nyz += N_tensor_array[6*i+4];
               Nzz += N_tensor_array[6*i+5];
               // // Print tensor: uncomment if you want to check the tensor components
               // std::cout << "*----------- total tensor -------------*" << std::endl;
               // std::cout << "i = " << i << "\tNat_cell_i = " << dipole::internal::cells_num_atoms_in_cell[i]  << "\tN_self_i = " << N_self_array[i] << std::endl;
               // //std::cout << "lc = " << lc << "\ti = " << i << "\tNat_cell_i = " << dipole::internal::cells_num_atoms_in_cell[i]  << "\tN_self_i = " << N_self_array[i] << std::endl;
               // std::cout << Nxx << "\t" << Nxy << "\t" << Nxz << "\n";
               // std::cout << Nxy << "\t" << Nyy << "\t" << Nyz << "\n";
               // std::cout << Nxz << "\t" << Nyz << "\t" << Nzz << "\n";
               // std::cout << "*----------------------------------*" << std::endl;
               // std::cout << std::endl;
            }
         }

         // Normalise N by the total number of magnetic atoms ~ volume
         Nxx =  Nxx / ( double(num_atoms_magnetic) * double(num_atoms_magnetic) );
         Nxy =  Nxy / ( double(num_atoms_magnetic) * double(num_atoms_magnetic) );
         Nxz =  Nxz / ( double(num_atoms_magnetic) * double(num_atoms_magnetic) );
         Nyy =  Nyy / ( double(num_atoms_magnetic) * double(num_atoms_magnetic) );
         Nyz =  Nyz / ( double(num_atoms_magnetic) * double(num_atoms_magnetic) );
         Nzz =  Nzz / ( double(num_atoms_magnetic) * double(num_atoms_magnetic) );

         // // Print tensor: uncomment if you want to check the tensor components
         // std::cout << "\n*----------- total tensor -------------*" << std::endl;
         // // std::cout << "i = " << i << "\tNat_cell_i = " << dipole::internal::cells_num_atoms_in_cell[i]  << "\tN_self_i = " << N_self_array[i] << std::endl;
         // // //std::cout << "lc = " << lc << "\ti = " << i << "\tNat_cell_i = " << dipole::internal::cells_num_atoms_in_cell[i]  << "\tN_self_i = " << N_self_array[i] << std::endl;
         // std::cout << "\ncells_non_zero\t" << cells_non_zero << std::endl;
         // std::cout << "\nVtot\t" << Vtot << "\tVtot/Nmag\t" << Vtot/double(num_atoms_magnetic) << std::endl;
         // std::cout << Nxx << "\t" << Nxy << "\t" << Nxz << "\n";
         // std::cout << Nxy << "\t" << Nyy << "\t" << Nyz << "\n";
         // std::cout << Nxz << "\t" << Nyz << "\t" << Nzz << "\n";
         // std::cout << "*----------------------------------*" << std::endl;
         // std::cout << std::endl;

         Nxx =  -(Nxx * Vtot)/(4.0*M_PI) + 0.3333333333333;
         Nxy =  -(Nxy * Vtot)/(4.0*M_PI) ;
         Nxz =  -(Nxz * Vtot)/(4.0*M_PI) ;
         Nyy =  -(Nyy * Vtot)/(4.0*M_PI) + 0.3333333333333;
         Nyz =  -(Nyz * Vtot)/(4.0*M_PI) ;
         Nzz =  -(Nzz * Vtot)/(4.0*M_PI) + 0.3333333333333;

         // Write demag factor to log file zlog << zTs() <<
         zlog << zTs() << "Demagnetisation tensor in format Nxx   Nxy   Nxz   Nyx   Nyy   Nyz   Nzx   Nzy   Nzz :\n";
         zlog << zTs() << Nxx << "\t" << Nxy << "\t" << Nxz << "\t";
         zlog <<          Nxy << "\t" << Nyy << "\t" << Nyz << "\t";
         zlog <<          Nxz << "\t" << Nyz << "\t" << Nzz << "\n";
      }
      // // Clear memory
      // N_tensor_array.clear();

      //--------------------------------------------------/
      // End of output dipolar tensor
      //--------------------------------------------------/

      }

      return;
   }
   //-----------------------------------------------------------------------------
   // Function to finalise the dipole module at the end of the simulation
   //-----------------------------------------------------------------------------
   void finalize(){
      if(!dipole::activated) return;
      if(dipole::internal::solver == dipole::internal::atomisticfft){
         dipole::internal::atomistic_fft::finalize_atomistic_fft_solver();
      }
      if(dipole::internal::solver == dipole::internal::fft){
         dipole::internal::finalize_fft_solver();
      }
      return;
   }

} // end of dipole namespace
