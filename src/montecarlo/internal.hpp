//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Adam Laverack and Richard Evans 2017. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//

#ifndef MONTECARLO_INTERNAL_H_
#define MONTECARLO_INTERNAL_H_
//
//---------------------------------------------------------------------
// This header file defines shared internal data structures and
// functions for the montecarlo module. These functions and
// variables should not be accessed outside of this module.
//---------------------------------------------------------------------

// C++ standard library headers
#include <cmath>
#include <vector>

// Vampire headers
#include "constants.hpp"
#include "montecarlo.hpp"
#include "random.hpp"
#include "sim.hpp"

namespace montecarlo{

   //-------------------------------------------------------------------------
   // Internal shared variables
   //-------------------------------------------------------------------------


   namespace internal{

      //-------------------------------------------------------------------------
      // Internal data type definitions
      //-------------------------------------------------------------------------

      // order in which atoms are chosen for Monte Carlo moves (montecarlo:site-order)
      enum class site_order_t { random, domains };

      //-------------------------------------------------------------------------
      // Internal shared variables
      //-------------------------------------------------------------------------

      //Materials Variables
      extern int num_materials;
      extern std::vector<double> temperature_rescaling_alpha;
      extern std::vector<double> temperature_rescaling_Tc;
      extern std::vector<double> mu_s_SI;

      //MC Variables
      extern double delta_angle;    // Tuned angle for Monte Carlo trial move
      extern double adaptive_sigma; // sigma trial width for adaptive move

      extern std::vector<double> Sold;
      extern std::vector<double> Snew;

      //MC-MPI variables
      extern std::vector<std::vector<int> > c_octants; //Core atoms of each octant
      extern std::vector<std::vector<int> > b_octants; //Boundary atoms of each octant

      // Site order and domains (serial Monte Carlo, see domains.cpp)
      extern site_order_t site_order;     // random (default) or domains
      extern double domain_size;          // requested domain size (Angstroms), 0 = automatic
      extern std::vector<int> domain_start; // domain d holds domain_atoms[domain_start[d]] ... [domain_start[d+1]-1]
      extern std::vector<int> domain_atoms; // atoms of each domain, domains ordered by colour
      extern std::vector<std::vector<int> > c_octant_block_start; // parallel: blocks of the core atoms of each octant
      extern std::vector<std::vector<int> > b_octant_block_start; // parallel: blocks of the boundary atoms of each octant
      //-------------------------------------------------------------------------
      // Internal function declarations
      //-------------------------------------------------------------------------
      void mc_move(const std::vector<double>&, std::vector<double>&);
      void initialize_domains(const int num_atoms);
      double longest_interaction(const int num_atoms);
      void sort_into_blocks(std::vector<int>& atom_list, std::vector<int>& block_start, const double block_size);
      long long check_octants();

      // Metropolis move, inline because it is called for every Monte Carlo move (serial and parallel)
      //---------------------------------------------------------------------------
      // Makes one Monte Carlo (Metropolis) move of atom: a trial spin direction is
      // accepted with probability min(1, exp(-dE/kBT)). Returns true if rejected.
      //------------------------------------------------------------------------------
      inline bool try_move(const int atom,
                           std::vector<double>& x_spin_array,
                           std::vector<double>& y_spin_array,
                           std::vector<double>& z_spin_array,
                           const std::vector<int>& type_array,
                           const std::vector<double>& sigma_array,
                           const std::vector<double>& rescaled_material_kBTBohr){

         // get material id
         const int imaterial=type_array[atom];

         // Calculate range for move
         internal::delta_angle=sigma_array[imaterial];

         // Save old spin position
         internal::Sold[0] = x_spin_array[atom];
         internal::Sold[1] = y_spin_array[atom];
         internal::Sold[2] = z_spin_array[atom];

         // Make Monte Carlo move
         internal::mc_move(internal::Sold, internal::Snew);

         // Calculate current energy
         const double Eold = sim::calculate_spin_energy(atom);

         // Copy new spin position
         x_spin_array[atom] = internal::Snew[0];
         y_spin_array[atom] = internal::Snew[1];
         z_spin_array[atom] = internal::Snew[2];

         // Calculate new energy
         const double Enew = sim::calculate_spin_energy(atom);

         // Calculate difference in Joules/mu_B
         const double DE = (Enew-Eold)*internal::mu_s_SI[imaterial]*constants::i_muB; //1/constants::muB

         // Check for lower energy state and accept unconditionally
         if(DE<0) return false;

         // Otherwise evaluate probability for move
         if(exp(-DE*rescaled_material_kBTBohr[imaterial]) >= mtrandom::grnd()) return false;

         // If rejected reset spin coordinates
         x_spin_array[atom] = internal::Sold[0];
         y_spin_array[atom] = internal::Sold[1];
         z_spin_array[atom] = internal::Sold[2];

         return true;

      }


   } // end of internal namespace

} // end of montecarlo namespace

#endif //MONTECARLO_INTERNAL_H_
