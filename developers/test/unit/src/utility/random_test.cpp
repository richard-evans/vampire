//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2026. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//
//   Tests of the simulation random number generator (mtrandom::grnd) and its
//   three algorithms: known-answer values, checkpoint state round trips, and
//   that the Mersenne Twister option gives the same numbers as MTRand.
//
//------------------------------------------------------------------------------

// C++ standard library headers
#include <iostream>
#include <cmath>
#include <vector>

// include header for test functions
#include "random.hpp"
#include "utility_test.hpp"

namespace ut{
   namespace utility{

//------------------------------------------------------------------------------
// draws n numbers from grnd, saves the state, draws m more, restores the state
// and checks the same m numbers come again
//------------------------------------------------------------------------------
int check_state_round_trip(const char* name, const int n, const int m){

   for(int i = 0; i < n; i++) mtrandom::grnd.i32();

   std::vector<uint32_t> state(624);
   int32_t p = mtrandom::grnd.get_state(state);

   std::vector<uint32_t> first(m);
   for(int i = 0; i < m; i++) first[i] = mtrandom::grnd.i32();

   if(!mtrandom::grnd.set_state(state, p)){
      std::cout << "FAIL: " << name << ": set_state refused its own state" << std::endl;
      return 1;
   }
   for(int i = 0; i < m; i++){
      if(mtrandom::grnd.i32() != first[i]){
         std::cout << "FAIL: " << name << ": number " << i << " differs after restoring the state" << std::endl;
         return 1;
      }
   }
   return 0;

}

int test_random(const bool verbose){

   if(verbose) std::cout << "Testing random number generators" << std::endl;

   int ec = 0;

   //---------------------------------------------------------------------------
   // Philox4x32-10 known-answer values (Random123 kat_vectors)
   //---------------------------------------------------------------------------
   {
      const uint32_t ctr[3][4] = { {0, 0, 0, 0},
                                   {0xffffffffu, 0xffffffffu, 0xffffffffu, 0xffffffffu},
                                   {0x243f6a88u, 0x85a308d3u, 0x13198a2eu, 0x03707344u} };
      const uint32_t key[3][2] = { {0, 0}, {0xffffffffu, 0xffffffffu}, {0xa4093822u, 0x299f31d0u} };
      const uint32_t expected[3][4] = { {0x6627e8d5u, 0xe169c58du, 0xbc57ac4cu, 0x9b00dbd8u},
                                        {0x408f276du, 0x41c83b0eu, 0xa20bc7c6u, 0x6d5451fdu},
                                        {0xd16cfe09u, 0x94fdccebu, 0x5001e420u, 0x24126ea1u} };
      for(int t = 0; t < 3; t++){
         uint32_t out[4];
         mtrandom::philox4x32_10(ctr[t], key[t], out);
         for(int i = 0; i < 4; i++){
            if(out[i] != expected[t][i]){
               std::cout << "FAIL: Philox4x32-10 known-answer vector " << t << " word " << i << std::endl;
               ec++;
            }
         }
      }
   }

   //---------------------------------------------------------------------------
   // Philox stream: seed s is the key {s, 0x5EED5EED}, counter 0, 1, 2 ...
   //---------------------------------------------------------------------------
   {
      mtrandom::grnd.set_generator(mtrandom::generator_t::philox);
      mtrandom::grnd.seed(12345u);
      const uint32_t key[2] = {12345u, 0x5EED5EEDu};
      for(uint32_t block = 0; block < 3; block++){
         const uint32_t ctr[4] = {block, 0, 0, 0};
         uint32_t out[4];
         mtrandom::philox4x32_10(ctr, key, out);
         for(int i = 0; i < 4; i++){
            if(mtrandom::grnd.i32() != out[i]){
               std::cout << "FAIL: Philox stream block " << block << " word " << i << std::endl;
               ec++;
            }
         }
      }
      ec += check_state_round_trip("Philox (mid block)", 6, 10);
      ec += check_state_round_trip("Philox (block boundary)", 2, 10);
   }

   //---------------------------------------------------------------------------
   // xoshiro256+ seeded with splitmix64(12345): upper 32 bits of the first five
   // outputs, from an independent implementation of the published algorithm
   //---------------------------------------------------------------------------
   {
      mtrandom::grnd.set_generator(mtrandom::generator_t::xoshiro256plus);
      mtrandom::grnd.seed(12345u);
      const uint32_t expected[5] = {0x4f2790d7u, 0xd2ae33f2u, 0xa28f6ee2u, 0x213ef47au, 0x6fca7fc6u};
      for(int i = 0; i < 5; i++){
         if(mtrandom::grnd.i32() != expected[i]){
            std::cout << "FAIL: xoshiro256+ output " << i << std::endl;
            ec++;
         }
      }
      ec += check_state_round_trip("xoshiro256+", 3, 10);
   }

   //---------------------------------------------------------------------------
   // Mersenne Twister option: same numbers as MTRand with the same seed
   //---------------------------------------------------------------------------
   {
      std::vector<uint32_t> reference(2000);
      MTRand mt;
      mt.seed(2137082040u);
      for(int i = 0; i < 2000; i++) reference[i] = mt.i32();

      mtrandom::grnd.set_generator(mtrandom::generator_t::mersenne_twister);
      mtrandom::grnd.seed(2137082040u);
      for(int i = 0; i < 2000; i++){
         if(mtrandom::grnd.i32() != reference[i]){
            std::cout << "FAIL: Mersenne Twister option differs from MTRand at number " << i << std::endl;
            ec++;
            break;
         }
      }
      ec += check_state_round_trip("Mersenne Twister", 700, 10);
   }

   //---------------------------------------------------------------------------
   // a state written by one algorithm is refused by another
   //---------------------------------------------------------------------------
   {
      std::vector<uint32_t> state(624);
      mtrandom::grnd.set_generator(mtrandom::generator_t::xoshiro256plus);
      mtrandom::grnd.seed(1u);
      int32_t p = mtrandom::grnd.get_state(state);
      mtrandom::grnd.set_generator(mtrandom::generator_t::philox);
      if(mtrandom::grnd.set_state(state, p)){ std::cout << "FAIL: Philox accepted a xoshiro256+ state" << std::endl; ec++; }
      mtrandom::grnd.set_generator(mtrandom::generator_t::mersenne_twister);
      if(mtrandom::grnd.set_state(state, p)){ std::cout << "FAIL: Mersenne Twister accepted a xoshiro256+ state" << std::endl; ec++; }
   }

   //---------------------------------------------------------------------------
   // uniform numbers lie in [0, 1) and have mean close to 1/2
   //---------------------------------------------------------------------------
   {
      const mtrandom::generator_t generators[3] = {mtrandom::generator_t::mersenne_twister,
                                                   mtrandom::generator_t::xoshiro256plus,
                                                   mtrandom::generator_t::philox};
      for(int g = 0; g < 3; g++){
         mtrandom::grnd.set_generator(generators[g]);
         mtrandom::grnd.seed(42u);
         const int n = 1000000;
         double sum = 0.0;
         for(int i = 0; i < n; i++){
            const double u = mtrandom::grnd();
            if(u < 0.0 || u >= 1.0){ std::cout << "FAIL: uniform number outside [0,1), generator " << g << std::endl; ec++; break; }
            sum += u;
         }
         // standard error of the mean is 1/sqrt(12 n) = 2.9e-4; allow 5 sigma
         if(std::abs(sum/n - 0.5) > 1.5e-3){ std::cout << "FAIL: mean of uniform numbers " << sum/n << ", generator " << g << std::endl; ec++; }
      }
   }

   // leave the default algorithm selected for any later test
   mtrandom::grnd.set_generator(mtrandom::generator_t::mersenne_twister);

   if(verbose) std::cout << (ec == 0 ? "random: PASS" : "random: FAIL") << std::endl;

   return ec;

}

   } // end of utility namespace
} // end of ut namespace
