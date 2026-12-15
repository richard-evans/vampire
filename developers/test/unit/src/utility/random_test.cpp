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

// the full definition of an atom's keyed numbers (src/random/random.cpp)
namespace mtrandom{
   void keyed_gaussians_rare(const uint32_t c[4], const uint32_t k[2], double& gx, double& gy, double& gz);
}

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

   //---------------------------------------------------------------------------
   // thermal noise keyed by atom and step
   //---------------------------------------------------------------------------
   {
      const int n = 200000;
      std::vector<uint64_t> keys(n);
      for(int a = 0; a < n; a++) keys[a] = (uint64_t(a % 50) << 16) | (uint64_t(a / 50) << 32) | uint64_t(a % 3);
      std::vector<double> x(n), y(n), z(n);
      mtrandom::thermal_step = 7;
      mtrandom::keyed_gaussian_fill(x.data(), y.data(), z.data(), keys.data(), n);

      // every atom agrees with the full (rare case) definition of its three numbers,
      // which also covers the atoms that took the common case
      const uint32_t k[2] = {uint32_t(mtrandom::integration_seed), 0u};
      for(int a = 0; a < n; a++){
         const uint32_t c[4] = {uint32_t(keys[a]), uint32_t(keys[a] >> 32), 7u, 0u};
         double gx, gy, gz;
         mtrandom::keyed_gaussians_rare(c, k, gx, gy, gz);
         if(gx != x[a] || gy != y[a] || gz != z[a]){
            std::cout << "FAIL: keyed noise of atom " << a << " differs from its sequential definition" << std::endl;
            ec++;
            break;
         }
      }

      // an atom's numbers do not depend on its place in the array or the other atoms
      const int probe[3] = {0, 12345, n - 1};
      for(int p = 0; p < 3; p++){
         double px, py, pz;
         mtrandom::keyed_gaussian_fill(&px, &py, &pz, &keys[probe[p]], 1);
         if(px != x[probe[p]] || py != y[probe[p]] || pz != z[probe[p]]){
            std::cout << "FAIL: keyed noise of atom " << probe[p] << " depends on the other atoms" << std::endl;
            ec++;
         }
      }

      // the next step gives different numbers
      mtrandom::thermal_step = 8;
      double nx, ny, nz;
      mtrandom::keyed_gaussian_fill(&nx, &ny, &nz, &keys[0], 1);
      if(nx == x[0] && ny == y[0] && nz == z[0]){ std::cout << "FAIL: keyed noise repeats in the next step" << std::endl; ec++; }

      // moments of the 3n numbers: mean 0, variance 1, <g^4> = 3, P(|g| > 4) = 6.33e-5
      double m1 = 0.0, m2 = 0.0, m4 = 0.0, tail = 0.0;
      for(int a = 0; a < n; a++){
         const double g[3] = {x[a], y[a], z[a]};
         for(int i = 0; i < 3; i++){ const double g2 = g[i]*g[i]; m1 += g[i]; m2 += g2; m4 += g2*g2; if(g2 > 16.0) tail += 1.0; }
      }
      const double N = 3.0*n;
      m1 /= N; m2 /= N; m4 /= N; tail /= N;
      // standard errors: mean 1/sqrt(N) = 1.3e-3, variance sqrt(2/N) = 1.8e-3, <g^4> sqrt(96/N) = 1.3e-2; allow 5 sigma
      if(std::abs(m1) > 6.5e-3 || std::abs(m2 - 1.0) > 9.1e-3 || std::abs(m4 - 3.0) > 6.3e-2 || tail > 2.0e-4){
         std::cout << "FAIL: keyed noise moments mean " << m1 << " variance " << m2 << " <g^4> " << m4 << " P(|g|>4) " << tail << std::endl;
         ec++;
      }
      mtrandom::thermal_step = 0;
   }

   // leave the default algorithm selected for any later test
   mtrandom::grnd.set_generator(mtrandom::generator_t::mersenne_twister);

   if(verbose) std::cout << (ec == 0 ? "random: PASS" : "random: FAIL") << std::endl;

   return ec;

}

   } // end of utility namespace
} // end of ut namespace
