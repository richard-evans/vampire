//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Jack B. Collings (2022), Sam Westmoreland and Richard Evans 2017.
//   All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//

// C++ standard library headers

// Vampire headers
#include "anisotropy.hpp"

// anisotropy module headers
#include "internal.hpp"

namespace anisotropy{

   //--------------------------------------------------------------------------------
   // Function to get second order uniaxial anisotropy constant for a given material
   //--------------------------------------------------------------------------------
   double get_anisotropy_constant(const int material){
      return internal::mp[material].ku2;
   }

   //--------------------------------------------------------------------------------
   // Function to get second order uniaxial anisotropy constant for a given material
   //--------------------------------------------------------------------------------
   double get_ku2(const int material){
      return internal::mp[material].ku2;
   }

   //--------------------------------------------------------------------------------
   // Function to get second order theta first order phi anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k2r1(const int material){
      return internal::mp[material].k2r1;
   }

   //--------------------------------------------------------------------------------
   // Function to get second order theta first order phi odd anisotropy constant for
   // a given material
   //--------------------------------------------------------------------------------
   double get_k2r1_odd(const int material){
      return internal::mp[material].k2r1_odd;
   }

   //--------------------------------------------------------------------------------
   // Function to get second order theta second order phi anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k2r2(const int material){
      return internal::mp[material].k2r2;
   }

   //--------------------------------------------------------------------------------
   // Function to get second order theta second order phi odd anisotropy constant for
   // a given material
   //--------------------------------------------------------------------------------
   double get_k2r2_odd(const int material){
      return internal::mp[material].k2r2_odd;
   }

   //--------------------------------------------------------------------------------
   // Function to get fourth order uniaxial anisotropy constant for a given material
   //--------------------------------------------------------------------------------
   double get_ku4(const int material){
      return internal::mp[material].ku4;
   }

   //--------------------------------------------------------------------------------
   // Function to get fourth order theta first order phi anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k4r1(const int material){
      return internal::mp[material].k4r1;
   }

   //--------------------------------------------------------------------------------
   // Function to get fourth order theta first order phi odd anisotropy constant for
   // a given material
   //--------------------------------------------------------------------------------
   double get_k4r1_odd(const int material){
      return internal::mp[material].k4r1_odd;
   }

   //--------------------------------------------------------------------------------
   // Function to get fourth order theta second order phi anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k4r2(const int material){
      return internal::mp[material].k4r2;
   }

   //--------------------------------------------------------------------------------
   // Function to get fourth order theta second order phi odd anisotropy constant for
   // a given material
   //--------------------------------------------------------------------------------
   double get_k4r2_odd(const int material){
      return internal::mp[material].k4r2_odd;
   }

   //--------------------------------------------------------------------------------
   // Function to get fourth order theta fourth order phi anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k4r4(const int material){
      return internal::mp[material].k4r4;
   }

   //--------------------------------------------------------------------------------
   // Function to get fourth order theta third order phi anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k4r3(const int material){
      return internal::mp[material].k4r3;
   }

   //--------------------------------------------------------------------------------
   // Function to get fourth order theta third order phi odd anisotropy constant for
   // a given material
   //--------------------------------------------------------------------------------
   double get_k4r3_odd(const int material){
      return internal::mp[material].k4r3_odd;
   }

   //--------------------------------------------------------------------------------
   // Function to get fourth order theta fourth order phi odd anisotropy constant for
   // a given material
   //--------------------------------------------------------------------------------
   double get_k4r4_odd(const int material){
      return internal::mp[material].k4r4_odd;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order uniaxial anisotropy constant for a given material
   //--------------------------------------------------------------------------------
   double get_ku6(const int material){
      return internal::mp[material].ku6;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order theta first order phi anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k6r1(const int material){
      return internal::mp[material].k6r1;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order theta first order phi odd anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k6r1_odd(const int material){
      return internal::mp[material].k6r1_odd;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order theta second order phi anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k6r2(const int material){
      return internal::mp[material].k6r2;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order theta second order phi odd anisotropy constant for
   // a given material
   //--------------------------------------------------------------------------------
   double get_k6r2_odd(const int material){
      return internal::mp[material].k6r2_odd;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order theta third order phi anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k6r3(const int material){
      return internal::mp[material].k6r3;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order theta third order phi odd anisotropy constant for
   // a given material
   //--------------------------------------------------------------------------------
   double get_k6r3_odd(const int material){
      return internal::mp[material].k6r3_odd;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order theta fourth order phi anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k6r4(const int material){
      return internal::mp[material].k6r4;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order theta fourth order phi odd anisotropy constant for
   // a given material
   //--------------------------------------------------------------------------------
   double get_k6r4_odd(const int material){
      return internal::mp[material].k6r4_odd;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order theta fifth order phi anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k6r5(const int material){
      return internal::mp[material].k6r5;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order theta fifth order phi odd anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k6r5_odd(const int material){
      return internal::mp[material].k6r5_odd;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order theta sixth order phi anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k6r6(const int material){
      return internal::mp[material].k6r6;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order theta sixth order phi odd anisotropy constant for a
   // given material
   //--------------------------------------------------------------------------------
   double get_k6r6_odd(const int material){
      return internal::mp[material].k6r6_odd;
   }

   //--------------------------------------------------------------------------------
   // Function to get fourth order cubic anisotropy constant for a given material
   //--------------------------------------------------------------------------------
   double get_kc4(const int material){
      return internal::mp[material].kc4;
   }

   //--------------------------------------------------------------------------------
   // Function to get sixth order cubic anisotropy constant for a given material
   //--------------------------------------------------------------------------------
   double get_kc6(const int material){
      return internal::mp[material].kc6;
   }

   //--------------------------------------------------------------------------------
   // Function to get unit vector defining axis for uniaxial anisotropy for a
   // material
   //--------------------------------------------------------------------------------
   std::vector<double> get_ku_vector(const int material){
      return internal::mp[material].ku_vector;
   }

   std::vector<double> get_kr_vector(const int material){
      return internal::mp[material].kr_vector;
   }

   std::vector<double> get_kl_vector(const int material){
      return internal::mp[material].kl_vector;
   }

   //--------------------------------------------------------------------------------
   // Function to get pointer to neel tensor
   //--------------------------------------------------------------------------------
   std::vector<double> get_neel_tensor() {
      return internal::neel_tensor;
   }

   //--------------------------------------------------------------------------------
   // Function to determine if Neel anisotropy is enabled
   //--------------------------------------------------------------------------------
   bool is_neel_enabled() {
      return internal::enable_neel_anisotropy;
   }
   //--------------------------------------------------------------------------------
   // Function to determine if fourth order Neel anisotropy is enabled
   //--------------------------------------------------------------------------------
   bool is_neel_fourth_order_enabled() {
      return internal::enable_neel_fourth_order_anisotropy;
   }
   //--------------------------------------------------------------------------------
   // Function to determine if Rotational anisotropy is enabled
   //--------------------------------------------------------------------------------
   bool is_rotational_enabled() {
      return internal::enable_rotational_anisotropy;
   }
   //--------------------------------------------------------------------------------
   // Functions to determine if triaxial, lattice, rotated cubic or simple fourth
   // order biaxial anisotropy is enabled
   //--------------------------------------------------------------------------------
   bool is_triaxial_enabled() {
      return internal::enable_triaxial_anisotropy || internal::enable_triaxial_anisotropy_rotated ||
             internal::enable_triaxial_fourth_order || internal::enable_triaxial_fourth_order_rotated;
   }
   bool is_lattice_enabled() {
      return internal::enable_lattice_anisotropy;
   }
   bool is_cubic_rotation_enabled() {
      return internal::enable_cubic_fourth_order_rotation;
   }
   bool is_biaxial_fourth_order_simple_enabled() {
      return internal::enable_biaxial_fourth_order_simple;
   }
} // end of anisotropy namespace
