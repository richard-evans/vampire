//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2014. All rights reserved.
//
//------------------------------------------------------------------------------

// C++ standard library headers
#include <cmath>
#include <algorithm>

// Vampire headers
#include "ltmp.hpp"
#include "random.hpp"
#include "create.hpp"

// Local temperature pulse headers
#include "internal.hpp"

namespace ltmp{

   //-----------------------------------------------------------------------------
   // Function for updating local temperature fields
   //-----------------------------------------------------------------------------
   void update_localised_temperature(const double time_from_start){

      // calculate local temperature
      if(ltmp::internal::gradient == false) ltmp::internal::calculate_local_temperature_pulse(time_from_start);
      else ltmp::internal::calculate_local_temperature_gradient();

      // store number of local atoms as local constant for compiler
      const int num_local_atoms = ltmp::internal::num_local_atoms;

      // Initialise thermal field random numbers (keyed by atom and step, or from the sequence)
      if(mtrandom::keyed_thermal_noise){
         mtrandom::keyed_gaussian_fill(ltmp::internal::x_field_array.data(), ltmp::internal::y_field_array.data(),
                                       ltmp::internal::z_field_array.data(), create::atom_keys.data(), num_local_atoms);
      }
      else{
         mtrandom::gaussian_fill(ltmp::internal::x_field_array.data(), num_local_atoms);
         mtrandom::gaussian_fill(ltmp::internal::y_field_array.data(), num_local_atoms);
         mtrandom::gaussian_fill(ltmp::internal::z_field_array.data(), num_local_atoms);
      }

      // check for temperature rescaling
      if(ltmp::internal::temperature_rescaling){
         // calculate local thermal field for all atoms with rescaled temperature
         for(int atom=0; atom<ltmp::internal::num_local_atoms; ++atom) {
            const int cell = ltmp::internal::atom_temperature_index[atom]; /// get cell index for atom temperature (Te or Tp)
            const double rootT = ltmp::internal::root_temperature_array[cell]; /// get sqrt(T) for atom
            const double sigma = ltmp::internal::atom_sigma[atom]; /// unrolled list of thermal prefactor

            // Calculate temperature rescaling (using root_T for performance)
            const double alpha = ltmp::internal::atom_rescaling_alpha[atom];
            const double root_Tc = ltmp::internal::atom_rescaling_root_Tc[atom];
            // if T<Tc T/Tc = (T/Tc)^alpha else T = T
            const double rescaled_rootT = rootT < root_Tc ? root_Tc*pow(rootT/root_Tc,alpha) : rootT;

            ltmp::internal::x_field_array[atom]*= sigma*rescaled_rootT;
            ltmp::internal::y_field_array[atom]*= sigma*rescaled_rootT;
            ltmp::internal::z_field_array[atom]*= sigma*rescaled_rootT;
         }
      }
      // otherwise use faster version without rescaling
      else{
         // calculate local thermal field for all atoms
         for(int atom=0; atom<ltmp::internal::num_local_atoms; ++atom) {
            const int cell = ltmp::internal::atom_temperature_index[atom]; /// get cell index for atom temperature (Te or Tp)
            const double rootT = ltmp::internal::root_temperature_array[cell]; /// get sqrt(T) for atom
            const double sigma = ltmp::internal::atom_sigma[atom]; /// unrolled list of thermal prefactor

            ltmp::internal::x_field_array[atom]*= sigma*rootT;
            ltmp::internal::y_field_array[atom]*= sigma*rootT;
            ltmp::internal::z_field_array[atom]*= sigma*rootT;
         }
      }

      return;
   }

   //-----------------------------------------------------------------------------
   // Function for setting the thermal field array to the local thermal fields
   // (overwrites, as the thermal field array is not reset between steps)
   //-----------------------------------------------------------------------------
   void get_localised_thermal_fields(std::vector<double>& x_thermal_field_array,
                               std::vector<double>& y_thermal_field_array,
                               std::vector<double>& z_thermal_field_array,
                               const int start_index,
                               const int end_index){

      // Copy local thermal fields
      for(int i=start_index; i<end_index; ++i) x_thermal_field_array[i] = ltmp::internal::x_field_array[i];
      for(int i=start_index; i<end_index; ++i) y_thermal_field_array[i] = ltmp::internal::y_field_array[i];
      for(int i=start_index; i<end_index; ++i) z_thermal_field_array[i] = ltmp::internal::z_field_array[i];

      return;
   }

} // end of ltmp namespace
