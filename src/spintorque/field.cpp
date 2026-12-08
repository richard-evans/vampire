//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   GNU GPL (version 2) licence (see licence file for details).
//
//   (c) R F L Evans and P Chureemart 2014. All rights reserved.
//
//------------------------------------------------------------------------------

// C++ standard library headers
#include <vector>
#include <iostream>

// Vampire headers
#include "material.hpp"
#include "spintorque.hpp"

// Spin Torque headers
#include "internal.hpp"

namespace st{


   //-----------------------------------------------------------------------------
   // Function for updating spin torque fields
   //-----------------------------------------------------------------------------
   void update_spin_torque_fields(const std::vector<double>& x_spin_array,
                                  const std::vector<double>& y_spin_array,
                                  const std::vector<double>& z_spin_array,
                                  const std::vector<int>& atom_type_array,
                                  const std::vector<double>& mu_s_array){

      if(st::internal::enabled==false) return;


      // update magnetisations
      st::internal::update_cell_magnetisation(x_spin_array, y_spin_array, z_spin_array, atom_type_array, mu_s_array);

      // calculate spin_accumulation
      st::internal::calculate_spin_accumulation();

      // determine spin torque field and copy to atomic internal field arrays
      for(int atom=0; atom<st::internal::num_local_atoms; ++atom) {
            const int cell3 = 3*st::internal::atom_st_index[atom];
            const double i_mu_s = 1.0/(mu_s_array[atom_type_array[atom]]);
            st::internal::x_field_array[atom] = st::internal::spin_torque[cell3+0]*i_mu_s;
            st::internal::y_field_array[atom] = st::internal::spin_torque[cell3+1]*i_mu_s;
            st::internal::z_field_array[atom] = st::internal::spin_torque[cell3+2]*i_mu_s;
            /*std::cout << atom << "\t" << st::internal::x_field_array[atom] << "\t";
            std::cout << st::internal::y_field_array[atom] << "\t" << st::internal::z_field_array[atom] << "\t";
            std::cout << i_mu_s << "\t" << mu_s_array[atom_type_array[atom]] << std::endl;
            std::cin.get();*/
      }

   }

   //-----------------------------------------------------------------------------
   // Function for adding the atomic spin torque fields to the spin field array
   //
   // The s-d field v of the spin accumulation exerts the torque -gamma S x v on
   // each spin. Added to the effective field of the explicit (Landau-Lifshitz)
   // form of the LLG,
   //
   //    dS/dt = -gamma/(1+a^2) [ S x B + a S x (S x B) ],
   //
   // the damping would also act on v. The field B_st = v - a S x v applies
   // exactly the torque -gamma S x v for any damping a (Meo et al, J. Phys.:
   // Condens. Matter 35, 025801 (2023)), as for the STT and SOT fields in
   // simulate/fields.cpp. The correction depends on the instantaneous spin, so
   // it is evaluated with the spin dependent fields at each integrator stage.
   // The torque is not conservative and has no energy.
   //-----------------------------------------------------------------------------
   void add_spin_torque_fields(const std::vector<double>& x_spin_array,
                               const std::vector<double>& y_spin_array,
                               const std::vector<double>& z_spin_array,
                               const std::vector<int>& atom_type_array,
                               std::vector<double>& x_total_spin_field_array,
                               std::vector<double>& y_total_spin_field_array,
                               std::vector<double>& z_total_spin_field_array,
                               const int start_index,
                               const int end_index){

      if(st::internal::enabled==false) return;

      for(int atom=start_index; atom<end_index; ++atom){

         const double alpha = mp::material[atom_type_array[atom]].alpha;

         const double sx = x_spin_array[atom];
         const double sy = y_spin_array[atom];
         const double sz = z_spin_array[atom];

         const double vx = st::internal::x_field_array[atom];
         const double vy = st::internal::y_field_array[atom];
         const double vz = st::internal::z_field_array[atom];

         x_total_spin_field_array[atom] += vx - alpha*(sy*vz - sz*vy);
         y_total_spin_field_array[atom] += vy - alpha*(sz*vx - sx*vz);
         z_total_spin_field_array[atom] += vz - alpha*(sx*vy - sy*vx);

      }

      return;
   }

} // end of st namespace
