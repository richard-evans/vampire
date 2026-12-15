//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2026. All rights reserved.
//
//------------------------------------------------------------------------------

// C++ standard library headers
#include <vector>

// Vampire headers
#include "atoms.hpp"
#include "material.hpp"
#include "sim.hpp"

namespace sim{

   // LLG prefactors of each atom (see sim.hpp)
   std::vector<double> atom_one_oneplusalpha_sq;
   std::vector<double> atom_alpha_oneplusalpha_sq;

   //---------------------------------------------------------------------------
   // Copies the LLG prefactors of each material to every atom of that material,
   // so that the integrators read them as a simple array (which vectorises)
   // instead of looking up the material of each atom
   //---------------------------------------------------------------------------
   void set_llg_prefactors(){

      atom_one_oneplusalpha_sq.resize(atoms::num_atoms);
      atom_alpha_oneplusalpha_sq.resize(atoms::num_atoms);

      for(int atom = 0; atom < atoms::num_atoms; atom++){
         const int imaterial = atoms::type_array[atom];
         atom_one_oneplusalpha_sq[atom]   = mp::material[imaterial].one_oneplusalpha_sq;
         atom_alpha_oneplusalpha_sq[atom] = mp::material[imaterial].alpha_oneplusalpha_sq;
      }

      return;

   }

} // end of namespace sim
