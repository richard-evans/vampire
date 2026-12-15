//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Richard F L Evans 2017. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//

// C++ standard library headers

// Vampire headers
#include "atoms.hpp" // for exchange list type defs
#include "exchange.hpp"

// exchange module headers
#include "internal.hpp"

namespace exchange{

   //---------------------------------------------------------------------------
   // Calculate isotropic exchange energy for a single spin
   //---------------------------------------------------------------------------
   double spin_exchange_energy_isotropic(const int atom, const double sx, const double sy, const double sz){

      // energy
      double energy=0.0;

      // exchange list holds one value per neighbour with material exchange constants (see exchange_fields.cpp)
      const bool one_value_per_neighbour = internal::use_material_exchange_constants;

      // Loop over neighbouring spins to calculate exchange
      for(int nn = atoms::neighbour_list_start_index[atom]; nn <= atoms::neighbour_list_end_index[atom]; ++nn){

         const int natom = atoms::neighbour_list_array[nn];
         const int iid = one_value_per_neighbour ? nn : atoms::neighbour_interaction_type_array[nn]; // position in exchange list
         const double Jij = atoms::i_exchange_list[iid].Jij;

         // note: sum over j only (not sum over i for j) leads to a silent factor 1/2 in exchange energy value
         //       - must be normalised in statistics to account for double sum
         energy -= Jij * (atoms::x_spin_array[natom] * sx + atoms::y_spin_array[natom] * sy + atoms::z_spin_array[natom] * sz);

      }

      return energy;

   }

   //---------------------------------------------------------------------------
   // Calculate vectorial exchange energy for a single spin
   //---------------------------------------------------------------------------
   double spin_exchange_energy_vectorial(const int atom, const double sx, const double sy, const double sz){

      // energy
      double energy=0.0;

      // exchange list holds one value per neighbour with material exchange constants (see exchange_fields.cpp)
      const bool one_value_per_neighbour = internal::use_material_exchange_constants;

      // Loop over neighbouring spins to calculate exchange
      for(int nn = atoms::neighbour_list_start_index[atom]; nn <= atoms::neighbour_list_end_index[atom]; ++nn){

         const int natom = atoms::neighbour_list_array[nn];
         const int iid = one_value_per_neighbour ? nn : atoms::neighbour_interaction_type_array[nn]; // position in exchange list
         const double Jij[3]={atoms::v_exchange_list[iid].Jij[0],
                              atoms::v_exchange_list[iid].Jij[1],
                              atoms::v_exchange_list[iid].Jij[2]};

         // note: sum over j only (not sum over i for j) leads to a silent factor 1/2 in exchange energy value
         //       - must be normalised in statistics to account for double sum
         energy -= ( Jij[0] * atoms::x_spin_array[natom] * sx +
                     Jij[1] * atoms::y_spin_array[natom] * sy +
                     Jij[2] * atoms::z_spin_array[natom] * sz);

      }

      return energy;

   }

   //---------------------------------------------------------------------------
   // Calculate tensorial exchange energy for a single spin
   //---------------------------------------------------------------------------
   double spin_exchange_energy_tensorial(const int atom, const double sx, const double sy, const double sz){

      // energy
      double energy=0.0;

      // exchange list holds one value per neighbour with material exchange constants (see exchange_fields.cpp)
      const bool one_value_per_neighbour = internal::use_material_exchange_constants;

      // Loop over neighbouring spins to calculate exchange
      for(int nn = atoms::neighbour_list_start_index[atom]; nn <= atoms::neighbour_list_end_index[atom]; ++nn){

         const int natom = atoms::neighbour_list_array[nn];
         const int iid = one_value_per_neighbour ? nn : atoms::neighbour_interaction_type_array[nn]; // position in exchange list
         const double Jij[3][3]={{atoms::t_exchange_list[iid].Jij[0][0],
                                  atoms::t_exchange_list[iid].Jij[0][1],
                                  atoms::t_exchange_list[iid].Jij[0][2]},

                                 {atoms::t_exchange_list[iid].Jij[1][0],
                                  atoms::t_exchange_list[iid].Jij[1][1],
                                  atoms::t_exchange_list[iid].Jij[1][2]},

                                 {atoms::t_exchange_list[iid].Jij[2][0],
                                  atoms::t_exchange_list[iid].Jij[2][1],
                                  atoms::t_exchange_list[iid].Jij[2][2]}};

         const double S[3]={atoms::x_spin_array[natom],atoms::y_spin_array[natom],atoms::z_spin_array[natom]};

         // note: sum over j only (not sum over i for j) leads to a silent factor 1/2 in exchange energy value
         //       - must be normalised in statistics to account for double sum
         energy -= (Jij[0][0] * S[0] * sx + Jij[0][1] * S[1] * sx + Jij[0][2] * S[2] * sx +
                    Jij[1][0] * S[0] * sy + Jij[1][1] * S[1] * sy + Jij[1][2] * S[2] * sy +
                    Jij[2][0] * S[0] * sz + Jij[2][1] * S[1] * sz + Jij[2][2] * S[2] * sz);

      }

      return energy;

   }

   //---------------------------------------------------------------------------
   // Bilinear exchange field of atom, h = sum_j J_ij S_j (isotropic, vectorial
   // or tensorial, with the same exchange constants as the energies above), from
   // the current spins of its neighbours. Its exchange energy is then
   // E = -(S . h) for any direction S of its own spin, so a Monte Carlo move
   // needs the neighbours only once (see sim::calculate_spin_energy_change).
   //---------------------------------------------------------------------------
   void single_spin_field(const int atom, double& hx, double& hy, double& hz){

      hx = 0.0;
      hy = 0.0;
      hz = 0.0;

      // exchange list holds one value per neighbour with material exchange constants (see exchange_fields.cpp)
      const bool one_value_per_neighbour = internal::use_material_exchange_constants;

      const int start = atoms::neighbour_list_start_index[atom];
      const int end   = atoms::neighbour_list_end_index[atom];

      switch(internal::exchange_type){

         case exchange::isotropic:
            for(int nn = start; nn <= end; ++nn){
               const int natom = atoms::neighbour_list_array[nn];
               const int iid = one_value_per_neighbour ? nn : atoms::neighbour_interaction_type_array[nn]; // position in exchange list
               const double Jij = atoms::i_exchange_list[iid].Jij;
               hx += Jij * atoms::x_spin_array[natom];
               hy += Jij * atoms::y_spin_array[natom];
               hz += Jij * atoms::z_spin_array[natom];
            }
            break;

         case exchange::vectorial:
            for(int nn = start; nn <= end; ++nn){
               const int natom = atoms::neighbour_list_array[nn];
               const int iid = one_value_per_neighbour ? nn : atoms::neighbour_interaction_type_array[nn]; // position in exchange list
               hx += atoms::v_exchange_list[iid].Jij[0] * atoms::x_spin_array[natom];
               hy += atoms::v_exchange_list[iid].Jij[1] * atoms::y_spin_array[natom];
               hz += atoms::v_exchange_list[iid].Jij[2] * atoms::z_spin_array[natom];
            }
            break;

         case exchange::tensorial:
            for(int nn = start; nn <= end; ++nn){
               const int natom = atoms::neighbour_list_array[nn];
               const int iid = one_value_per_neighbour ? nn : atoms::neighbour_interaction_type_array[nn]; // position in exchange list
               const double sjx = atoms::x_spin_array[natom];
               const double sjy = atoms::y_spin_array[natom];
               const double sjz = atoms::z_spin_array[natom];
               hx += atoms::t_exchange_list[iid].Jij[0][0] * sjx + atoms::t_exchange_list[iid].Jij[0][1] * sjy + atoms::t_exchange_list[iid].Jij[0][2] * sjz;
               hy += atoms::t_exchange_list[iid].Jij[1][0] * sjx + atoms::t_exchange_list[iid].Jij[1][1] * sjy + atoms::t_exchange_list[iid].Jij[1][2] * sjz;
               hz += atoms::t_exchange_list[iid].Jij[2][0] * sjx + atoms::t_exchange_list[iid].Jij[2][1] * sjy + atoms::t_exchange_list[iid].Jij[2][2] * sjz;
            }
            break;

      }

      return;

   }

   //---------------------------------------------------------------------------
   // Calculate  exchange energy for single spin selecting the correct type
   //---------------------------------------------------------------------------
   double single_spin_energy(const int atom, const double sx, const double sy, const double sz){

      // select calculation based on exchange type
      switch(internal::exchange_type){

         case exchange::isotropic:
            return spin_exchange_energy_isotropic(atom, sx, sy, sz);
            break;


         case exchange::vectorial:
            return spin_exchange_energy_vectorial(atom, sx, sy, sz);
            break;


         case exchange::tensorial:
            return spin_exchange_energy_tensorial(atom, sx, sy, sz);
            break;

      }

      return 0.0;

   }

} // end of exchange namespace
