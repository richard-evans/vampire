//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2026. All rights reserved.
//
//------------------------------------------------------------------------------
//

// C++ standard library headers
#include <vector>

// Vampire headers
#include "atoms.hpp"
#include "exchange.hpp"

// exchange module headers
#include "internal.hpp"

namespace exchange{

   //---------------------------------------------------------------------------
   // Lists the atoms whose spins enter the exchange energy of atom: bilinear
   // neighbours, and biquadratic and four-spin neighbours (j, k and l) when
   // enabled. Atoms may appear more than once. Used at initialisation, for
   // example to check that Monte Carlo domains do not interact.
   //---------------------------------------------------------------------------
   void get_interacting_atoms(const int atom, std::vector<int>& interacting_atoms){

      interacting_atoms.clear();

      // bilinear exchange
      for(int nn = atoms::neighbour_list_start_index[atom]; nn <= atoms::neighbour_list_end_index[atom]; ++nn){
         interacting_atoms.push_back(atoms::neighbour_list_array[nn]);
      }

      // biquadratic exchange
      if(exchange::biquadratic){
         for(int nn = internal::biquadratic_neighbour_list_start_index[atom]; nn <= internal::biquadratic_neighbour_list_end_index[atom]; ++nn){
            interacting_atoms.push_back(internal::biquadratic_neighbour_list_array[nn]);
         }
      }

      // four-spin exchange
      if(exchange::four_spin){
         for(int nn = internal::four_spin_neighbour_list_start_index[atom]; nn <= internal::four_spin_neighbour_list_end_index[atom]; ++nn){
            interacting_atoms.push_back(internal::four_spin_neighbour_list_array_j[nn]);
            interacting_atoms.push_back(internal::four_spin_neighbour_list_array_k[nn]);
            interacting_atoms.push_back(internal::four_spin_neighbour_list_array_l[nn]);
         }
      }

      return;

   }

} // end of exchange namespace
