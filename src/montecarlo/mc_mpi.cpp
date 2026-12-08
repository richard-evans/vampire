//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Richard Evans and Adam Laverack 2017. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//
#ifdef MPICF
// Standard Libraries
#include "constants.hpp"
#include <cmath>
#include <iostream>
#include <algorithm>
#include <sstream>
#include <vector>

// Vampire Header files
#include "errors.hpp"
#include "atoms.hpp"
#include "vio.hpp"
#include "exchange.hpp"
#include "random.hpp"
#include "sim.hpp"
#include "vmpi.hpp"

// Internal header
#include "internal.hpp"

namespace montecarlo{

//------------------------------------------------------------------------------
// Initialise octant arrays to store which atom is in which octant for the
// checkerboard MC algorithm
//------------------------------------------------------------------------------
void mc_parallel_init(std::vector<double> &x, // atomic coordinates
                      std::vector<double> &y,
                      std::vector<double> &z,
                      double min_dim[3], // minimum dimensions on local processor
                      double max_dim[3]){ // maximum dimensions on local processor

   // Convenient shorthands
   int catoms = vmpi::num_core_atoms;
   int batoms = vmpi::num_bdry_atoms;

   double widthx = max_dim[0] - min_dim[0];
   double widthy = max_dim[1] - min_dim[1];
   double widthz = max_dim[2] - min_dim[2];

   int octant_num = 0; //Count which octant loop is in

   // Determines which core atoms are in which octant and pushes the index of those
   // atoms into the appropriate octant arrays.
   for(int zoct=0; zoct<2; zoct++){
      for(int yoct=0; yoct<2; yoct++){
         for(int xoct=0; xoct<2; xoct++){
            // Loop through all core atoms
            for (int i=0; i<catoms; i++){
               // Check if current atom is in desired octant
               if (   x[i] >= min_dim[0] + widthx*xoct*0.5 && x[i] < min_dim[0] + widthx*0.5 + widthx*xoct*0.5
                   && y[i] >= min_dim[1] + widthy*yoct*0.5 && y[i] < min_dim[1] + widthy*0.5 + widthy*yoct*0.5
                   && z[i] >= min_dim[2] + widthz*zoct*0.5 && z[i] < min_dim[2] + widthz*0.5 + widthz*zoct*0.5)
               {
                  internal::c_octants[octant_num].push_back(i);
               }
            }
            octant_num++;
         }
      }
   }

   octant_num = 0;
   //Sort boundary atoms into appropriate octant arrays.
   for(int zoct=0; zoct<2; zoct++){
      for(int yoct=0; yoct<2; yoct++){
         for(int xoct=0; xoct<2; xoct++){
            // Loop through all boundary atoms
            for (int i=catoms; i<catoms+batoms; i++){
               // Check if current atom is in desired octant
               if (   x[i] >= min_dim[0] + widthx*xoct*0.5 && x[i] < min_dim[0] + widthx*0.5 + widthx*xoct*0.5
                   && y[i] >= min_dim[1] + widthy*yoct*0.5 && y[i] < min_dim[1] + widthy*0.5 + widthy*yoct*0.5
                   && z[i] >= min_dim[2] + widthz*zoct*0.5 && z[i] < min_dim[2] + widthz*0.5 + widthz*zoct*0.5)
               {
                  internal::b_octants[octant_num].push_back(i);
               }
            }
            octant_num++;
         }
      }
   }

   //--------------------------------------------------------------------
   // check that all atoms have been allocated an octant
   //--------------------------------------------------------------------
   // core atoms
   int num_atoms_in_octants = 0;
   for(int i=0; i< 8; i++) num_atoms_in_octants += internal::c_octants[i].size();
   //std::cout<<"num_atoms_in_octants core "<<num_atoms_in_octants<<"\t"<<catoms<<std::endl;

   if(num_atoms_in_octants != catoms){
      err::fatal("Programmer error: missing atoms in core octants in parallel monte carlo initialisation");
   }
   // boundary atoms
   num_atoms_in_octants = 0;

   for(int i=0; i< 8; i++){
      num_atoms_in_octants += internal::b_octants[i].size();
      //std::cout<<"i="<<i<<"\t"<<internal::b_octants[i].size()<<std::endl;
   }
   //std::cout<<"num_atoms_in_octants boundary "<<num_atoms_in_octants<<"\t"<<batoms<<std::endl;
   if(num_atoms_in_octants != batoms){
      err::fatal("Programmer error: missing atoms in boundary octants in parallel monte carlo initialisation");
   }

   // check that the octants do not interact (see check_octants)
   internal::check_octants();

   // domain site order: sort the atoms of each octant into blocks (of side
   // montecarlo:domain-size, or the longest interaction by default)
   internal::c_octant_block_start.assign(8, std::vector<int>());
   internal::b_octant_block_start.assign(8, std::vector<int>());
   if(internal::site_order == internal::site_order_t::domains){
      double block_size = internal::longest_interaction(catoms + batoms);
      MPI_Allreduce(MPI_IN_PLACE, &block_size, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      if(internal::domain_size > 0.0) block_size = internal::domain_size;
      if(block_size <= 0.0) block_size = 1.0;
      for(int octant = 0; octant < 8; octant++){
         internal::sort_into_blocks(internal::c_octants[octant], internal::c_octant_block_start[octant], block_size);
         internal::sort_into_blocks(internal::b_octants[octant], internal::b_octant_block_start[octant], block_size);
      }
      zlog << zTs() << "Monte Carlo site order: domains (parallel): atoms of each octant sorted into blocks of " << block_size
           << " A; " << internal::c_octant_block_start[0].size() - 1 << " blocks for the "
           << internal::c_octants[0].size() << " core atoms of octant 0 on rank 0" << std::endl;
   }

   // set flag to indicate that parallel MC has been initialised
   mc_parallel_initialized = true;

}

//------------------------------------------------------------------------------
// Checks that the octants make the parallel Monte Carlo correct: all ranks
// update the same octant at the same time and only exchange halo spins after
// each octant, so no atom may interact with a halo atom of the same octant
// (on another rank, or a periodic copy of an atom of this rank, whose spin
// would be out of date). This holds if half of the local domain width is at
// least the longest interaction. Returns the number of such interactions on
// all ranks (written to the log file).
//------------------------------------------------------------------------------
long long internal::check_octants(){

   const int num_local_atoms = vmpi::num_core_atoms + vmpi::num_bdry_atoms;

   // octant of each local atom
   std::vector<int> octant_of_atom(atoms::num_atoms, -1); // local and halo atoms
   for(int octant = 0; octant < 8; octant++){
      for(unsigned int n = 0; n < internal::c_octants[octant].size(); n++) octant_of_atom[internal::c_octants[octant][n]] = octant;
      for(unsigned int n = 0; n < internal::b_octants[octant].size(); n++) octant_of_atom[internal::b_octants[octant][n]] = octant;
   }

   // send the octants of boundary atoms to the ranks that hold them as halo atoms (same pattern as the spin halo swap)
   std::vector<int> send_octant(vmpi::send_atom_translation_array.size());
   std::vector<int> recv_octant(vmpi::recv_atom_translation_array.size());
   for(unsigned int i = 0; i < send_octant.size(); i++) send_octant[i] = octant_of_atom[vmpi::send_atom_translation_array[i]];

   std::vector<MPI_Request> requests;
   for(int p = 0; p < vmpi::num_processors; p++){
      if(vmpi::send_num_array[p] != 0){
         requests.push_back(MPI_Request());
         MPI_Isend(&send_octant[vmpi::send_start_index_array[p]], vmpi::send_num_array[p], MPI_INT, p, 61, MPI_COMM_WORLD, &requests.back());
      }
      if(vmpi::recv_num_array[p] != 0){
         requests.push_back(MPI_Request());
         MPI_Irecv(&recv_octant[vmpi::recv_start_index_array[p]], vmpi::recv_num_array[p], MPI_INT, p, 61, MPI_COMM_WORLD, &requests.back());
      }
   }
   MPI_Waitall(requests.size(), requests.data(), MPI_STATUSES_IGNORE);
   for(unsigned int i = 0; i < recv_octant.size(); i++) octant_of_atom[vmpi::recv_atom_translation_array[i]] = recv_octant[i];

   // count interactions of local atoms with halo atoms of the same octant
   long long num_violations = 0;
   std::vector<int> interacting_atoms;
   for(int atom = 0; atom < num_local_atoms; atom++){
      exchange::get_interacting_atoms(atom, interacting_atoms);
      for(unsigned int n = 0; n < interacting_atoms.size(); n++){
         const int j = interacting_atoms[n];
         if(j >= num_local_atoms && octant_of_atom[j] == octant_of_atom[atom]) num_violations++;
      }
   }
   MPI_Allreduce(MPI_IN_PLACE, &num_violations, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);

   zlog << zTs() << "Parallel Monte Carlo octant check: " << num_violations
        << " interactions between atoms of the same octant on different ranks (or with out-of-date periodic copies)" << std::endl;

   if(num_violations > 0){
      // longest interaction, for the message
      double r_max = longest_interaction(num_local_atoms);
      MPI_Allreduce(MPI_IN_PLACE, &r_max, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      std::ostringstream message;
      message << "The parallel Monte Carlo needs each process's part of the system to be at least twice the longest "
              << "interaction (2 x " << r_max << " A) wide in every direction in which the system is divided between "
              << "processes or is periodic, so that processes never update interacting spins at the same time ("
              << num_violations << " interactions affected). Please use fewer MPI processes.";
      err::fatal(message.str());
   }

   return num_violations;

}

//------------------------------------------------------------------------------
// Makes as many moves as there are atoms in atom_list, on atoms chosen at
// random from the list (montecarlo:site-order = random), or block by block
// (montecarlo:site-order = domains: for each block, as many moves as it has
// atoms, chosen at random within the block). Returns the number of rejected
// moves.
//------------------------------------------------------------------------------
static double octant_moves(const std::vector<int>& atom_list,
                           const std::vector<int>& block_start,
                           std::vector<double>& x_spin_array,
                           std::vector<double>& y_spin_array,
                           std::vector<double>& z_spin_array,
                           const std::vector<int>& type_array,
                           const std::vector<double>& sigma_array,
                           const std::vector<double>& rescaled_material_kBTBohr){

   double num_rejected = 0.0;

   if(internal::site_order == internal::site_order_t::domains){
      const int num_blocks = block_start.size() - 1;
      for(int block = 0; block < num_blocks; block++){
         const int first = block_start[block];
         const int num_block_atoms = block_start[block+1] - first;
         for(int i = 0; i < num_block_atoms; i++){
            const int atom = atom_list[first + int(num_block_atoms*mtrandom::grnd())];
            if(internal::try_move(atom, x_spin_array, y_spin_array, z_spin_array, type_array, sigma_array, rescaled_material_kBTBohr)) num_rejected += 1.0;
         }
      }
   }
   else{
      const int nmoves = atom_list.size();
      for(int i = 0; i < nmoves; i++){
         const int atom = atom_list[int(nmoves*mtrandom::grnd())];
         if(internal::try_move(atom, x_spin_array, y_spin_array, z_spin_array, type_array, sigma_array, rescaled_material_kBTBohr)) num_rejected += 1.0;
      }
   }

   return num_rejected;

}

//------------------------------------------------------------------------------
// Integrates a Monte Carlo step in parallel
//------------------------------------------------------------------------------
void mc_step_parallel(std::vector<double> &x_spin_array,
                      std::vector<double> &y_spin_array,
                      std::vector<double> &z_spin_array,
                      std::vector<int> &type_array){

   // Material dependent temperature rescaling
   std::vector<double> rescaled_material_kBTBohr(internal::num_materials);
   std::vector<double> sigma_array(internal::num_materials); // range for tuned gaussian random move
   for(int m=0; m<internal::num_materials; ++m){
      double alpha = internal::temperature_rescaling_alpha[m];
      double Tc = internal::temperature_rescaling_Tc[m];
      double rescaled_temperature = sim::temperature < Tc ? Tc*pow(sim::temperature/Tc,alpha) : sim::temperature;
      rescaled_material_kBTBohr[m] = constants::muB/(rescaled_temperature*constants::kB);
      sigma_array[m] = rescaled_temperature < 1.0 ? 0.02 : pow(1.0/rescaled_material_kBTBohr[m],0.2)*0.08;
   }

   double statistics_moves = 0.0;
   double statistics_reject = 0.0;

   // loop over all octants
   for(int octant = 0; octant < 8; octant++) {

      //Initialise non-blocking send
      vmpi::mpi_init_halo_swap();

      //---------------------------------
      // Integrate core region
      //---------------------------------
      statistics_moves  += internal::c_octants[octant].size();
      statistics_reject += octant_moves(internal::c_octants[octant], internal::c_octant_block_start[octant],
                                        x_spin_array, y_spin_array, z_spin_array, type_array, sigma_array, rescaled_material_kBTBohr);

      // Finish non-blocking data send/receive
      vmpi::mpi_complete_halo_swap();

      //---------------------------------
      // Integrate boundary region
      //---------------------------------
      statistics_moves  += internal::b_octants[octant].size();
      statistics_reject += octant_moves(internal::b_octants[octant], internal::b_octant_block_start[octant],
                                        x_spin_array, y_spin_array, z_spin_array, type_array, sigma_array, rescaled_material_kBTBohr);

      // Swap timers compute -> wait
      vmpi::TotalComputeTime+=vmpi::SwapTimer(vmpi::ComputeTime, vmpi::WaitTime);

      // Wait for other processors
      vmpi::barrier();

      // Swap timers wait -> compute
      vmpi::TotalWaitTime += vmpi::SwapTimer(vmpi::WaitTime, vmpi::ComputeTime);

   } // end of octant loop

   //Collect statistics from all processors
   double global_statistics_moves = 0.0;
   double global_statistics_reject = 0.0;
   MPI_Allreduce(&statistics_moves, &global_statistics_moves, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
   MPI_Allreduce(&statistics_reject, &global_statistics_reject, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

   // calculate new adaptive step sigma angle (on per-processor basis using local, not global stats)
   if(montecarlo::algorithm == montecarlo::adaptive){
      const double last_rejection_rate = statistics_reject / statistics_moves;
      const double factor = 0.5 / last_rejection_rate;
      montecarlo::internal::adaptive_sigma *= factor;
      // check for excessive range (too small angle takes too long to grow, too large does not improve performance) and truncate
      if (montecarlo::internal::adaptive_sigma > 60.0 || montecarlo::internal::adaptive_sigma < 1e-5) montecarlo::internal::adaptive_sigma = 60.0;
   }

   // Save statistics to sim namespace variable
   sim::mc_statistics_moves += global_statistics_moves;
   sim::mc_statistics_reject += global_statistics_reject;

   return;

}

} // End of namespace montecarlo
#endif
