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
//   Random number generator of the simulation (mtrandom::grnd): selection,
//   seeding and checkpoint state of the three algorithms (see hdr/random.hpp).
//
//   xoshiro256+: D. Blackman and S. Vigna, "Scrambled linear pseudorandom
//   number generators", ACM Trans. Math. Softw. 47, 36 (2021); seeded with
//   splitmix64 as its authors recommend.
//
//   Philox4x32-10: J. K. Salmon, M. A. Moraes, R. O. Dror and D. E. Shaw,
//   "Parallel random numbers: as easy as 1, 2, 3", SC11 (2011), as in the
//   Random123 library and cuRAND (curand_Philox4x32_10).
//
//------------------------------------------------------------------------------

// Vampire headers
#include "random.hpp"

namespace mtrandom{

   // algorithm selected in the input file (sim:integrator-random-generator)
   generator_t integration_generator = generator_t::mersenne_twister;

   //---------------------------------------------------------------------------
   // splitmix64: expands a seed into well mixed 64-bit words
   //---------------------------------------------------------------------------
   uint64_t splitmix64(uint64_t& x){
      x += 0x9E3779B97F4A7C15ULL;
      uint64_t z = x;
      z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
      z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
      return z ^ (z >> 31);
   }

   //---------------------------------------------------------------------------
   // Philox4x32-10: ten rounds of multiply, xor and key update
   //---------------------------------------------------------------------------
   void philox4x32_10(const uint32_t c[4], const uint32_t k[2], uint32_t out[4]){

      uint32_t c0 = c[0], c1 = c[1], c2 = c[2], c3 = c[3];
      uint32_t k0 = k[0], k1 = k[1];

      for(int round = 0; round < 10; round++){
         const uint64_t p0 = uint64_t(0xD2511F53u) * c0;
         const uint64_t p1 = uint64_t(0xCD9E8D57u) * c2;
         const uint32_t n0 = uint32_t(p1 >> 32) ^ c1 ^ k0;
         const uint32_t n2 = uint32_t(p0 >> 32) ^ c3 ^ k1;
         c1 = uint32_t(p1);
         c3 = uint32_t(p0);
         c0 = n0;
         c2 = n2;
         k0 += 0x9E3779B9u; // key schedule (Weyl sequence)
         k1 += 0xBB67AE85u;
      }

      out[0] = c0; out[1] = c1; out[2] = c2; out[3] = c3;

   }

   //---------------------------------------------------------------------------
   // next block of four Philox outputs; the 128-bit counter is incremented
   //---------------------------------------------------------------------------
   void integration_rng_t::philox_block(){

      philox4x32_10(philox_counter, philox_key, philox_out);
      philox_index = 0;

      // increment the counter (carry into the higher words)
      for(int i = 0; i < 4; i++){
         philox_counter[i]++;
         if(philox_counter[i] != 0) break;
      }

   }

   //---------------------------------------------------------------------------
   // 32-bit number from xoshiro256+ or Philox (i32() handles the Mersenne
   // Twister inline)
   //---------------------------------------------------------------------------
   uint32_t integration_rng_t::other_i32(){
      if(generator == generator_t::xoshiro256plus) return xoshiro_next();
      return philox_next();
   }

   //---------------------------------------------------------------------------
   // select the algorithm
   //---------------------------------------------------------------------------
   void integration_rng_t::set_generator(const generator_t new_generator){
      generator = new_generator;
   }

   //---------------------------------------------------------------------------
   // seed the selected algorithm
   //---------------------------------------------------------------------------
   void integration_rng_t::seed(const uint32_t s){

      if(generator == generator_t::mersenne_twister){
         mt.seed(s);
      }
      else if(generator == generator_t::xoshiro256plus){
         uint64_t x = s;
         for(int i = 0; i < 4; i++) xs[i] = splitmix64(x); // never all zero
      }
      else{
         // the seed is the key; the stream starts at counter zero
         philox_key[0] = s;
         philox_key[1] = 0x5EED5EEDu;
         for(int i = 0; i < 4; i++) philox_counter[i] = 0;
         philox_index = 4;
      }

   }

   //---------------------------------------------------------------------------
   // generator state for checkpoints (see hdr/random.hpp). Positions: 0-624
   // Mersenne Twister, -1 xoshiro256+ (8 words), -2 Philox (7 words)
   //---------------------------------------------------------------------------
   int32_t integration_rng_t::get_state(std::vector<uint32_t>& iostate){

      if(generator == generator_t::mersenne_twister) return mt.get_state(iostate);

      for(unsigned int i = 0; i < iostate.size(); i++) iostate[i] = 0;

      if(generator == generator_t::xoshiro256plus){
         for(int i = 0; i < 4; i++){
            iostate[2*i]   = uint32_t(xs[i]);
            iostate[2*i+1] = uint32_t(xs[i] >> 32);
         }
         return -1;
      }

      iostate[0] = philox_key[0];
      iostate[1] = philox_key[1];
      for(int i = 0; i < 4; i++) iostate[2+i] = philox_counter[i];
      iostate[6] = uint32_t(philox_index);
      return -2;

   }

   bool integration_rng_t::set_state(std::vector<uint32_t>& iostate, int32_t& iop){

      // state written by the selected algorithm?
      const int32_t expected = generator == generator_t::mersenne_twister ? 0 :
                               generator == generator_t::xoshiro256plus   ? -1 : -2;
      if( (expected == 0 && iop < 0) || (expected < 0 && iop != expected) ) return false;

      if(generator == generator_t::mersenne_twister){
         mt.set_state(iostate, iop);
      }
      else if(generator == generator_t::xoshiro256plus){
         for(int i = 0; i < 4; i++) xs[i] = uint64_t(iostate[2*i]) | (uint64_t(iostate[2*i+1]) << 32);
      }
      else{
         philox_key[0] = iostate[0];
         philox_key[1] = iostate[1];
         for(int i = 0; i < 4; i++) philox_counter[i] = iostate[2+i];
         // the counter has already moved past the current block: recompute it
         philox_index = int(iostate[6]);
         if(philox_index < 4){
            uint32_t c[4] = {philox_counter[0], philox_counter[1], philox_counter[2], philox_counter[3]};
            for(int i = 0; i < 4; i++){ // decrement with borrow
               c[i]--;
               if(c[i] != 0xFFFFFFFFu) break;
            }
            philox4x32_10(c, philox_key, philox_out);
         }
      }

      return true;

   }

} // end of namespace mtrandom
