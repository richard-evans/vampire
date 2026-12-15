//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2009-2026. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//
#ifndef RANDOM_H_
#define RANDOM_H_
#include <vector>
#include <stdint.h>
#include "mtrand.hpp"
namespace mtrandom
//==========================================================
// Namespace mtrandom
//==========================================================
{

   //---------------------------------------------------------------------------
   // Algorithms available for the random numbers of the simulation
   // (sim:integrator-random-generator)
   //
   //    mersenne_twister   MT19937 (default)
   //    xoshiro256plus     xoshiro256+ (Blackman and Vigna), upper 32 bits of
   //                       each 64-bit output; faster, especially with GCC/x86
   //    philox             Philox4x32-10 (Salmon et al., SC11), counter based,
   //                       used here as a stream (counter incremented per block
   //                       of four numbers), seed as key
   //---------------------------------------------------------------------------
   enum class generator_t { mersenne_twister, xoshiro256plus, philox };

   //---------------------------------------------------------------------------
   // Random number generator for the simulation (thermal fields, Monte Carlo,
   // LLB, LSF ...), mtrandom::grnd. It starts as MT19937; sim::run() switches
   // it to the selected algorithm where it seeds it for the integration, so
   // structure generation is the same whichever algorithm is chosen.
   //
   // The Mersenne Twister state is shared with every MTRand object (it is
   // static in MTRand_int32), as before.
   //---------------------------------------------------------------------------
   class integration_rng_t {

   public:

      // select the algorithm (seed it afterwards)
      void set_generator(const generator_t new_generator);
      generator_t get_generator() const { return generator; }

      // seed the selected algorithm
      void seed(const uint32_t s);

      // 32-bit random integer. The Mersenne Twister is inline; the other
      // algorithms are called out of line, which keeps this function small
      // enough to inline everywhere. Loops that draw many numbers (e.g.
      // gaussian_fill) test the algorithm once and call mt_i32(), xoshiro_i32()
      // or philox_i32() directly.
      uint32_t i32(){
         if(generator == generator_t::mersenne_twister) return mt.i32();
         return other_i32();
      }

      uint32_t mt_i32(){      return mt.i32(); }
      uint32_t xoshiro_i32(){ return xoshiro_next(); }
      uint32_t philox_i32(){  return philox_next(); }

      // double in the half-open interval [0, 1), 32-bit resolution
      double operator()(){
         return static_cast<double>(i32()) * (1. / 4294967296.); // divided by 2^32
      }

      // generator state for checkpoints: the 624-word Mersenne Twister state and
      // position; the other algorithms store their state in the first words and
      // return a negative position that identifies them. set_state() returns false
      // if the state was written by a different algorithm (state unchanged).
      int32_t get_state(std::vector<uint32_t>& iostate);
      bool set_state(std::vector<uint32_t>& iostate, int32_t& iop);

   private:

      generator_t generator = generator_t::mersenne_twister;

      uint32_t other_i32(); // xoshiro256+ or Philox, out of line (generators.cpp)

      MTRand mt;  // Mersenne Twister (shared static state)

      // xoshiro256+ state (never all zero)
      uint64_t xs[4] = {0x9E3779B97F4A7C15ULL, 0xBF58476D1CE4E5B9ULL, 0x94D049BB133111EBULL, 0x2545F4914F6CDD1DULL};

      uint32_t xoshiro_next(){
         const uint64_t result = xs[0] + xs[3];
         const uint64_t t = xs[1] << 17;
         xs[2] ^= xs[0];
         xs[3] ^= xs[1];
         xs[1] ^= xs[2];
         xs[0] ^= xs[3];
         xs[2] ^= t;
         xs[3] = (xs[3] << 45) | (xs[3] >> 19);
         return uint32_t(result >> 32); // upper bits: the lowest bits of xoshiro256+ are weak
      }

      // Philox4x32-10: key, counter, and the four outputs of the current block
      uint32_t philox_key[2] = {0, 0};
      uint32_t philox_counter[4] = {0, 0, 0, 0};
      uint32_t philox_out[4] = {0, 0, 0, 0};
      int philox_index = 4; // next output to use; 4 = new block needed

      void philox_block(); // compute the next block (not inline, called once in four)

      uint32_t philox_next(){
         if(philox_index == 4) philox_block();
         return philox_out[philox_index++];
      }

   };

   // one Philox4x32-10 evaluation: counter c (4 words) and key k (2 words) -> out
   void philox4x32_10(const uint32_t c[4], const uint32_t k[2], uint32_t out[4]);

   extern integration_rng_t grnd; /// single sequence of random numbers for the simulation
   extern generator_t integration_generator; /// algorithm selected in the input file
   extern double gaussian();
   extern void gaussian_fill(double* array, const int n); // n gaussian numbers, same as calling gaussian() n times

   //---------------------------------------------------------------------------
   // Thermal noise keyed by atom and step (sim:integrator-random-generator =
   // philox): the three gaussian numbers of an atom in a time step depend only
   // on the integration seed, the atom's key (create::atom_keys) and the step
   // number, so they are the same however the system is decomposed (as in the
   // multi-GPU version, src/mgpu/thermal.cu)
   //---------------------------------------------------------------------------
   extern bool keyed_thermal_noise; // thermal fields use keyed_gaussian_fill
   extern uint64_t thermal_step;    // number of the current integration step (advanced in increment_time)
   extern void keyed_gaussian_fill(double* x, double* y, double* z, const uint64_t* keys, const int n);
   extern double gaussianc(MTRand&);

   extern int voronoi_seed;
   extern uint32_t integration_seed; // sim:integrator-random-seed, 0 - 4,294,967,295
}


#endif /*RANDOM_H_*/
