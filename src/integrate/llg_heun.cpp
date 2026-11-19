//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Richard F L Evans 2026. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//

// Standard Libraries
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

// Vampire Header files
#include "atoms.hpp"
#include "errors.hpp"
#include "hamr.hpp"
#include "material.hpp"
#include "sim.hpp"
#include "vectorise.hpp"

// integrate module headers
#include "integrate.hpp"
#include "internal.hpp"

namespace LLG_arrays{

   // Local arrays for LLG integration
   std::vector <double> x_euler_array;
   std::vector <double> y_euler_array;
   std::vector <double> z_euler_array;

   std::vector <double> x_heun_array;
   std::vector <double> y_heun_array;
   std::vector <double> z_heun_array;

   std::vector <double> x_spin_storage_array;
   std::vector <double> y_spin_storage_array;
   std::vector <double> z_spin_storage_array;

   std::vector <double> x_initial_spin_array;
   std::vector <double> y_initial_spin_array;
   std::vector <double> z_initial_spin_array;

   bool LLG_set=false; ///< Flag to define state of LLG arrays (initialised/uninitialised)

}

namespace integrate{
namespace internal{

/// @brief LLG Initialisation function
///
/// @details Resizes arrays used for Heun integration
///
///
/// @section Information
/// @author  Richard Evans, richard.evans@york.ac.uk
/// @version 1.0
/// @date    07/02/2011
///
/// @return EXIT_SUCCESS
///
/// @internal
///   Created:    07/02/2011
///   Revision:     ---
///=====================================================================================
///
int LLGinit(){

   // check calling of routine if error checking is activated
   if(err::check==true){std::cout << "integrate::internal::LLG_init has been called" << std::endl;}

   using namespace LLG_arrays;

   x_spin_storage_array.resize(atoms::num_atoms,0.0);
   y_spin_storage_array.resize(atoms::num_atoms,0.0);
   z_spin_storage_array.resize(atoms::num_atoms,0.0);

   x_initial_spin_array.resize(atoms::num_atoms,0.0);
   y_initial_spin_array.resize(atoms::num_atoms,0.0);
   z_initial_spin_array.resize(atoms::num_atoms,0.0);

   x_euler_array.resize(atoms::num_atoms,0.0);
   y_euler_array.resize(atoms::num_atoms,0.0);
   z_euler_array.resize(atoms::num_atoms,0.0);

   x_heun_array.resize(atoms::num_atoms,0.0);
   y_heun_array.resize(atoms::num_atoms,0.0);
   z_heun_array.resize(atoms::num_atoms,0.0);

   // LLG prefactors of each atom
   sim::set_llg_prefactors();

   LLG_set=true;

   return EXIT_SUCCESS;
}

//-----------------------------------------------------------------------------------------
// Heun predictor (Euler step) for atoms first to last-1: stores the initial spins and
// the Euler gradients, and writes the normalised predicted spins to the new spin arrays
// (the spin arrays themselves in the serial version, the storage arrays for MPI)
//-----------------------------------------------------------------------------------------
void heun_predictor(const int first, const int last,
                    std::vector<double>& x_new_spin, std::vector<double>& y_new_spin, std::vector<double>& z_new_spin){

   using namespace LLG_arrays;

   const double dt = mp::dt;

   VECTORISE_ATOM_LOOP
   for(int atom = first; atom < last; atom++){

      const double one_oneplusalpha_sq   = sim::atom_one_oneplusalpha_sq[atom];
      const double alpha_oneplusalpha_sq = sim::atom_alpha_oneplusalpha_sq[atom];

      // Store local spin in S and local field in H
      const double S[3] = {atoms::x_spin_array[atom],atoms::y_spin_array[atom],atoms::z_spin_array[atom]};
      const double H[3] = { atoms::x_total_spin_field_array[atom] + atoms::x_total_external_field_array[atom] + atoms::x_thermal_field_array[atom],
                            atoms::y_total_spin_field_array[atom] + atoms::y_total_external_field_array[atom] + atoms::y_thermal_field_array[atom],
                            atoms::z_total_spin_field_array[atom] + atoms::z_total_external_field_array[atom] + atoms::z_thermal_field_array[atom] };

      // Store initial spin for the corrector
      x_initial_spin_array[atom] = S[0];
      y_initial_spin_array[atom] = S[1];
      z_initial_spin_array[atom] = S[2];

      // Calculate Delta S
      const double xyz[3] = { (one_oneplusalpha_sq)*(S[1]*H[2]-S[2]*H[1]) + (alpha_oneplusalpha_sq)*(S[1]*(S[0]*H[1]-S[1]*H[0])-S[2]*(S[2]*H[0]-S[0]*H[2])),
                              (one_oneplusalpha_sq)*(S[2]*H[0]-S[0]*H[2]) + (alpha_oneplusalpha_sq)*(S[2]*(S[1]*H[2]-S[2]*H[1])-S[0]*(S[0]*H[1]-S[1]*H[0])),
                              (one_oneplusalpha_sq)*(S[0]*H[1]-S[1]*H[0]) + (alpha_oneplusalpha_sq)*(S[0]*(S[2]*H[0]-S[0]*H[2])-S[1]*(S[1]*H[2]-S[2]*H[1])) };

      // Store dS in euler array
      x_euler_array[atom] = xyz[0];
      y_euler_array[atom] = xyz[1];
      z_euler_array[atom] = xyz[2];

      // Calculate Euler Step
      double S_new[3] = { S[0] + xyz[0]*dt,
                          S[1] + xyz[1]*dt,
                          S[2] + xyz[2]*dt };

      // Normalise Spin Length
      const double mod_S = 1.0/sqrt(S_new[0]*S_new[0] + S_new[1]*S_new[1] + S_new[2]*S_new[2]);

      x_new_spin[atom] = S_new[0]*mod_S;
      y_new_spin[atom] = S_new[1]*mod_S;
      z_new_spin[atom] = S_new[2]*mod_S;

   }

   return;

}

//-----------------------------------------------------------------------------------------
// Heun gradient (dS/dt at the predicted spins) for atoms first to last-1, stored in the
// heun arrays (MPI version, where the Heun step waits for the boundary atoms)
//-----------------------------------------------------------------------------------------
void heun_gradient(const int first, const int last){

   using namespace LLG_arrays;

   VECTORISE_ATOM_LOOP
   for(int atom = first; atom < last; atom++){

      const double one_oneplusalpha_sq   = sim::atom_one_oneplusalpha_sq[atom];
      const double alpha_oneplusalpha_sq = sim::atom_alpha_oneplusalpha_sq[atom];

      // Store local spin in S and local field in H
      const double S[3] = {atoms::x_spin_array[atom],atoms::y_spin_array[atom],atoms::z_spin_array[atom]};
      const double H[3] = { atoms::x_total_spin_field_array[atom] + atoms::x_total_external_field_array[atom] + atoms::x_thermal_field_array[atom],
                            atoms::y_total_spin_field_array[atom] + atoms::y_total_external_field_array[atom] + atoms::y_thermal_field_array[atom],
                            atoms::z_total_spin_field_array[atom] + atoms::z_total_external_field_array[atom] + atoms::z_thermal_field_array[atom] };

      // Calculate Delta S and store in heun array
      x_heun_array[atom] = (one_oneplusalpha_sq)*(S[1]*H[2]-S[2]*H[1]) + (alpha_oneplusalpha_sq)*(S[1]*(S[0]*H[1]-S[1]*H[0])-S[2]*(S[2]*H[0]-S[0]*H[2]));
      y_heun_array[atom] = (one_oneplusalpha_sq)*(S[2]*H[0]-S[0]*H[2]) + (alpha_oneplusalpha_sq)*(S[2]*(S[1]*H[2]-S[2]*H[1])-S[0]*(S[0]*H[1]-S[1]*H[0]));
      z_heun_array[atom] = (one_oneplusalpha_sq)*(S[0]*H[1]-S[1]*H[0]) + (alpha_oneplusalpha_sq)*(S[0]*(S[2]*H[0]-S[0]*H[2])-S[1]*(S[1]*H[2]-S[2]*H[1]));

   }

   return;

}

//-----------------------------------------------------------------------------------------
// Heun step for atoms first to last-1 from the initial spins, Euler and Heun gradients
// (MPI version)
//-----------------------------------------------------------------------------------------
void heun_step(const int first, const int last){

   using namespace LLG_arrays;

   const double half_dt = mp::half_dt;

   VECTORISE_ATOM_LOOP
   for(int atom = first; atom < last; atom++){

      const double S_new[3] = { x_initial_spin_array[atom] + half_dt*(x_euler_array[atom] + x_heun_array[atom]),
                                y_initial_spin_array[atom] + half_dt*(y_euler_array[atom] + y_heun_array[atom]),
                                z_initial_spin_array[atom] + half_dt*(z_euler_array[atom] + z_heun_array[atom]) };

      // Normalise Spin Length
      const double mod_S = 1.0/sqrt(S_new[0]*S_new[0] + S_new[1]*S_new[1] + S_new[2]*S_new[2]);

      atoms::x_spin_array[atom] = S_new[0]*mod_S;
      atoms::y_spin_array[atom] = S_new[1]*mod_S;
      atoms::z_spin_array[atom] = S_new[2]*mod_S;

   }

   return;

}

//-----------------------------------------------------------------------------------------
// Heun corrector for atoms first to last-1 (serial version): the Heun gradient at the
// predicted spins and the Heun step together in one loop
//-----------------------------------------------------------------------------------------
void heun_corrector(const int first, const int last){

   using namespace LLG_arrays;

   const double half_dt = mp::half_dt;

   VECTORISE_ATOM_LOOP
   for(int atom = first; atom < last; atom++){

      const double one_oneplusalpha_sq   = sim::atom_one_oneplusalpha_sq[atom];
      const double alpha_oneplusalpha_sq = sim::atom_alpha_oneplusalpha_sq[atom];

      // Store local (predicted) spin in S and local field in H
      const double S[3] = {atoms::x_spin_array[atom],atoms::y_spin_array[atom],atoms::z_spin_array[atom]};
      const double H[3] = { atoms::x_total_spin_field_array[atom] + atoms::x_total_external_field_array[atom] + atoms::x_thermal_field_array[atom],
                            atoms::y_total_spin_field_array[atom] + atoms::y_total_external_field_array[atom] + atoms::y_thermal_field_array[atom],
                            atoms::z_total_spin_field_array[atom] + atoms::z_total_external_field_array[atom] + atoms::z_thermal_field_array[atom] };

      // Calculate Delta S (Heun gradient)
      const double xyz[3] = { (one_oneplusalpha_sq)*(S[1]*H[2]-S[2]*H[1]) + (alpha_oneplusalpha_sq)*(S[1]*(S[0]*H[1]-S[1]*H[0])-S[2]*(S[2]*H[0]-S[0]*H[2])),
                              (one_oneplusalpha_sq)*(S[2]*H[0]-S[0]*H[2]) + (alpha_oneplusalpha_sq)*(S[2]*(S[1]*H[2]-S[2]*H[1])-S[0]*(S[0]*H[1]-S[1]*H[0])),
                              (one_oneplusalpha_sq)*(S[0]*H[1]-S[1]*H[0]) + (alpha_oneplusalpha_sq)*(S[0]*(S[2]*H[0]-S[0]*H[2])-S[1]*(S[1]*H[2]-S[2]*H[1])) };

      // Heun step from the initial spin with the average of the Euler and Heun gradients
      const double S_new[3] = { x_initial_spin_array[atom] + half_dt*(x_euler_array[atom] + xyz[0]),
                                y_initial_spin_array[atom] + half_dt*(y_euler_array[atom] + xyz[1]),
                                z_initial_spin_array[atom] + half_dt*(z_euler_array[atom] + xyz[2]) };

      // Normalise Spin Length
      const double mod_S = 1.0/sqrt(S_new[0]*S_new[0] + S_new[1]*S_new[1] + S_new[2]*S_new[2]);

      atoms::x_spin_array[atom] = S_new[0]*mod_S;
      atoms::y_spin_array[atom] = S_new[1]*mod_S;
      atoms::z_spin_array[atom] = S_new[2]*mod_S;

   }

   return;

}

/// @brief LLG Heun Integrator Corrector
///
/// @callgraph
/// @callergraph
///
/// @details Integrates the system using the LLG and Heun solver
///
///
/// @section Information
/// @author  Richard Evans, richard.evans@york.ac.uk
/// @version 1.0
/// @date    07/02/2011
///
/// @return EXIT_SUCCESS
///
/// @internal
///   Created:    05/02/2011
///   Revision:     ---
///=====================================================================================
///
int LLG_Heun(){

   // check calling of routine if error checking is activated
   if(err::check==true){std::cout << "integrate::internal::LLG_Heun has been called" << std::endl;}

   using namespace LLG_arrays;

   // Check for initialisation of LLG integration arrays
   if(LLG_set==false) LLGinit();

   const int num_atoms=atoms::num_atoms;

   // Atoms to integrate as [first, last+1) pairs: all, or the grains near the head (hamr:active-window)
   const std::vector<int> all_atoms = {0, num_atoms};
   const std::vector<int>& ranges = hamr::active_window_enabled() ? hamr::update_active_window() : all_atoms;

   // Calculate fields
   for(size_t r = 0; r < ranges.size(); r += 2) sim::calculate_spin_fields(ranges[r], ranges[r+1]);
   // all atoms, so that the thermal noise of an atom does not depend on the window
   sim::calculate_external_fields(0,num_atoms);

   // Calculate Euler step, writing the predicted spins straight to the spin arrays (all fields
   // are already calculated, and each atom reads only its own spin)
   for(size_t r = 0; r < ranges.size(); r += 2){
      heun_predictor(ranges[r], ranges[r+1], atoms::x_spin_array, atoms::y_spin_array, atoms::z_spin_array);
   }

   // Recalculate spin dependent fields
   for(size_t r = 0; r < ranges.size(); r += 2) sim::calculate_spin_fields(ranges[r], ranges[r+1]);

   // Calculate Heun gradients and step
   for(size_t r = 0; r < ranges.size(); r += 2) heun_corrector(ranges[r], ranges[r+1]);

   return EXIT_SUCCESS;
}

/// @brief LLG Heun Integrator (CUDA)
///
/// @callgraph
/// @callergraph
///
/// @details Integrates the system using the LLG and Heun solver
///
///
/// @section Information
/// @author  Richard Evans, richard.evans@york.ac.uk
/// @version 1.0
/// @date    05/02/2011
///
/// @return EXIT_SUCCESS
///
/// @internal
///   Created:    05/02/2011
///   Revision:     ---
///=====================================================================================
///
int LLG_Heun_cuda(){


   return EXIT_SUCCESS;
}

} // end of internal namespace
} // end of integrate namespace
