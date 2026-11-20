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
#include <vector>

// Vampire headers
#include "montecarlo.hpp"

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
      //-------------------------------------------------------------------------
      // Internal function declarations
      //-------------------------------------------------------------------------
      void mc_move(const std::vector<double>&, std::vector<double>&);
      void initialize_domains(const int num_atoms);

   } // end of internal namespace

} // end of montecarlo namespace

#endif //MONTECARLO_INTERNAL_H_
