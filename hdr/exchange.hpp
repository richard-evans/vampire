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

#ifndef EXCHANGE_H_
#define EXCHANGE_H_

// C++ standard library headers
#include <string>

// Vampire headers
#include "create.hpp"
#include "exchange_types.hpp"

class zval_t{
   public:
   double Jij;

   // constructor
   zval_t():
      Jij(0.0)
   {
   };
};

class zvec_t{
   public:
   double Jij[3];

   // constructor
   zvec_t()
   {
      Jij[0] = 0.0;
      Jij[1] = 0.0;
      Jij[2] = 0.0;
   };
};

class zten_t{
   public:
   double Jij[3][3];

   // constructor
   zten_t()
   {
      Jij[0][0] = 0.0;
      Jij[0][1] = 0.0;
      Jij[0][2] = 0.0;

      Jij[1][0] = 0.0;
      Jij[1][1] = 0.0;
      Jij[1][2] = 0.0;

      Jij[2][0] = 0.0;
      Jij[2][1] = 0.0;
      Jij[2][2] = 0.0;
   };
};

//--------------------------------------------------------------------------------
// Namespace for variables and functions for exchange module
//--------------------------------------------------------------------------------
namespace exchange{

   extern bool biquadratic; // flag to enable biquadratic exchange calculation
   extern bool four_spin; // flag to enable four spin exchange calculation

   //-----------------------------------------------------------------------------
   // Function to initialise exchange module
   //-----------------------------------------------------------------------------
   void initialize(std::vector<std::vector <neighbours::neighbour_t> >& bilinear,
                   std::vector<std::vector <neighbours::neighbour_t> >& biquadratic,
                   std::vector<std::vector <neighbours::vector_t> >& bilinear_vectors);

   //-----------------------------------------------------------------------------
   // Functions to set exchange type isotropic, vectorial or tensorial
   //-----------------------------------------------------------------------------
   unsigned int set_exchange_type(std::string exchange_type_string);
   unsigned int set_biquadratic_exchange_type(std::string exchange_type_string);

   //-----------------------------------------------------------------------------
   // Function to get exchange type isotropic (0), vectorial(1) or tensorial(2)
   //-----------------------------------------------------------------------------
   unsigned int get_exchange_type();

   //-----------------------------------------------------------------------------
   // Function to determine whether the vectors i->j of the bilinear neighbour list are needed
   //-----------------------------------------------------------------------------
   bool neighbour_vectors_needed();

   //---------------------------------------------------------------------------
   // List the atoms whose spins enter the exchange energy of atom (bilinear,
   // biquadratic and four-spin neighbours)
   //---------------------------------------------------------------------------
   void get_interacting_atoms(const int atom, std::vector<int>& interacting_atoms);

   //---------------------------------------------------------------------------
   // Calculate  exchange energy for single spin selecting the correct type
   //---------------------------------------------------------------------------
   double single_spin_energy(const int atom, const double sx, const double sy, const double sz);
   double single_spin_biquadratic_energy(const int atom, const double sx, const double sy, const double sz);
   double single_spin_four_spin_energy(const int atom, const double sx, const double sy, const double sz);

   //---------------------------------------------------------------------------
   // Bilinear exchange field of atom from its neighbours' spins: its bilinear
   // exchange energy is -(S . h) for any direction S of its own spin
   //---------------------------------------------------------------------------
   void single_spin_field(const int atom, double& hx, double& hy, double& hz);

   //---------------------------------------------------------------------------
   // Calculate DMI energy for single spin (antisymmetric part of exchange tensor)
   //---------------------------------------------------------------------------
   double single_spin_dmi_energy(const int atom, const double sx, const double sy, const double sz);

   //-----------------------------------------------------------------------------
   // Function to calculate exchange fields for spins between start and end index
   //-----------------------------------------------------------------------------
   void fields(const int start_index, // first atom for exchange interactions to be calculated
               const int end_index, // last +1 atom to be calculated
               const std::vector<int>& neighbour_list_start_index,
               const std::vector<int>& neighbour_list_end_index,
               const std::vector<int>& type_array, // type for atom
               const std::vector<int>& neighbour_list_array, // list of interactions between atoms
               const std::vector<int>& neighbour_interaction_type_array, // list of interaction type for each pair of atoms with value given in exchange list
               const std::vector <zval_t>& i_exchange_list, // list of isotropic exchange constants
               const std::vector <zvec_t>& v_exchange_list, // list of vectorial exchange constants
               const std::vector <zten_t>& t_exchange_list, // list of tensorial exchange constants
               const std::vector<double>& spin_array_x, // spin vectors for atoms
               const std::vector<double>& spin_array_y,
               const std::vector<double>& spin_array_z,
               std::vector<double>& field_array_x, // field vectors for atoms
               std::vector<double>& field_array_y,
               std::vector<double>& field_array_z);

   //---------------------------------------------------------------------------
   // Function to process input file parameters for exchange module
   //---------------------------------------------------------------------------
   bool match_input_parameter(std::string const key, std::string const word, std::string const value, std::string const unit, int const line);

   //---------------------------------------------------------------------------
   // Function to process material parameters
   //---------------------------------------------------------------------------
   bool match_material_parameter(std::string const word, std::string const value, std::string const unit, int const line, int const super_index, const int sub_index, const int max_materials = 100);

} // end of exchange namespace

#endif //EXCHANGE_H_
