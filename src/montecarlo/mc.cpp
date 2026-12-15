//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Richard Evans 2017. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//

// Standard Libraries
#include "constants.hpp"
#include <cmath>
#include <vector>

// Vampire Header files
#include "random.hpp"
#include "sim.hpp"

// Internal header
#include "internal.hpp"

namespace montecarlo{

//------------------------------------------------------------------------------
// Integrates a Monte Carlo step: num_atoms moves, on randomly chosen atoms
// (montecarlo:site-order = random, the default) or domain by domain
// (montecarlo:site-order = domains: for each domain, as many moves as it has
// atoms, on randomly chosen atoms of that domain; see domains.cpp)
//------------------------------------------------------------------------------
void mc_step(std::vector<double> &x_spin_array,
             std::vector<double> &y_spin_array,
             std::vector<double> &z_spin_array,
             int num_atoms,
             std::vector<int> &type_array){

      // calculate number of steps to calculate
      const int nmoves = num_atoms;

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

      if(internal::site_order == internal::site_order_t::domains){

         // set up domains on first use
         if(internal::domain_start.empty()) internal::initialize_domains(num_atoms);

         // loop over domains (ordered by colour)
         const int num_domains = internal::domain_start.size() - 1;
         for(int domain = 0; domain < num_domains; domain++){

            const int first = internal::domain_start[domain];
            const int num_domain_atoms = internal::domain_start[domain+1] - first;

            for(int i = 0; i < num_domain_atoms; i++){

               // add one to number of moves counter
               statistics_moves+=1.0;

               // pick atom in domain
               const int atom = internal::domain_atoms[first + int(num_domain_atoms*mtrandom::grnd())];

               if(internal::try_move(atom, x_spin_array, y_spin_array, z_spin_array, type_array, sigma_array, rescaled_material_kBTBohr)) statistics_reject += 1.0;

            }
         }

      }
      else{

         // loop over natoms to form a single Monte Carlo step
         for(int i=0;i<nmoves; i++){

            // add one to number of moves counter
            statistics_moves+=1.0;

            // pick atom
            const int atom = int(nmoves*mtrandom::grnd());

            if(internal::try_move(atom, x_spin_array, y_spin_array, z_spin_array, type_array, sigma_array, rescaled_material_kBTBohr)) statistics_reject += 1.0;

         }

      }

      // calculate new adaptive step sigma angle
      if(montecarlo::algorithm == montecarlo::adaptive){
         const double last_rejection_rate = statistics_reject / statistics_moves;
         const double factor = 0.5 / last_rejection_rate;
         montecarlo::internal::adaptive_sigma *= factor;
         // check for excessive range (too small angle takes too long to grow, too large does not improve performance) and truncate
         if (montecarlo::internal::adaptive_sigma > 60.0 || montecarlo::internal::adaptive_sigma < 1e-5) montecarlo::internal::adaptive_sigma = 60.0;
      }

      // Save statistics to sim namespace variable
      sim::mc_statistics_moves += statistics_moves;
      sim::mc_statistics_reject += statistics_reject;

      return;

   }

   } // End of namespace montecarlo
