//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2016. All rights reserved.
//
//------------------------------------------------------------------------------

// C++ standard library headers

// Vampire headers
#include "create.hpp"

// Internal create header
#include "internal.hpp"

namespace create{

   //----------------------------------------------------------------------------
   // Shared variables used with main vampire code
   //---------------------------------------------------------------------------
   int num_total_atoms_non_filler = 0;
   std::vector<uint64_t> atom_keys; // key of each atom, independent of the decomposition
   bool atom_keys_valid = false; // atom_keys set and distinct for the local atoms

      namespace internal{

         //----------------------------------------------------------------------------
         // Shared variables used within create module
         //---------------------------------------------------------------------------
         std::vector<create::internal::mp_t> mp; // array of material properties
         MTRand grnd; // general random number generator for create functions

         int alloy_seed  = 683614233;  // random seed to control alloying of atoms
         int grain_seed  = 1527349271; // create:grain-random-seed - seeds granular alloying (alloy.cpp), not the grain tessellation (see internal.hpp)
         int dilute_seed = 465865253;  // random seed to control dilution of atoms
         int mixing_seed = 100181363;  // random seed to control intermixing of atoms
         int spin_init_seed = 123456;  // random seed to control ranomised spin directions
         bool decomposition_independent_random = false; // random choices of creation drawn per atom key

         double faceted_particle_100_radius = 1.0; // 100 facet particle radius
         double faceted_particle_110_radius = 1.0; // 110 facet particle radius
         double faceted_particle_111_radius = 1.0; // 111 facet particle radius
         double cone_angle = 10.0; // factor to truncate cone

         double bubble_radius = 0.3333;
         double bubble_nucleation_height = 0.0;

         bool select_material_by_geometry = false; // Toggle override of input material type by geometry
         bool select_material_by_z_height = false; // Toggle overwriting of material id by z-height
         bool auto_unit_cell_categories = false;   // create:unit-cell-categories = auto

      } // end of internal namespace

} // end of create namespace
