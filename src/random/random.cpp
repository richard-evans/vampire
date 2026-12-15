//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2009-2012. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//
#include "random.hpp"
#include "vectorise.hpp"
#include <cmath>

using std::log;
using std::sqrt;

namespace mtrandom
//==========================================================
// Namespace mt random
//==========================================================
{

   int voronoi_seed=1951218893;
   uint32_t integration_seed=2137082040u;

   double x1,x2,w;
   double number1;
   double number2;
   bool logic=false;
   integration_rng_t grnd; // single sequence of random numbers for the simulation (hdr/random.hpp)


double gaussian_old(){
   using namespace mtrandom;

   if(logic==false){
      for(;;){
         x1 = 2.0*grnd() - 1.0;
         x2 = 2.0*grnd() - 1.0;
         w = x1*x1 + x2*x2;
         if(w<1.0) break;
      }
      w=sqrt((-2.0*log(w))/w);
      number1 = w*x1;
      number2 = w*x2;
      logic=true;
      return number1;
   }
   else {
      logic=false;
      return number2;
      }
}

  // Here is a revised version which is ~ 10x faster! gaussian() above takes ~ 30%
  //running time for LLG integration, now ~ 3%


/* gauss.c - gaussian random numbers, using the Ziggurat method
 *
 * Copyright (C) 2005  Jochen Voss.
 *
 * For details see the following article.
 *
 *     George Marsaglia, Wai Wan Tsang
 *     The Ziggurat Method for Generating Random Variables
 *     Journal of Statistical Software, vol. 5 (2000), no. 8
 *     http://www.jstatsoft.org/v05/i08/
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 *
 * $Id: gauss.c 6739 2005-11-12 02:47:20Z voss $
 */

//#include <math.h>
  //#include <assert.h>

//#include <gsl/gsl_rng.h>


/// position of right-most step
#define PARAM_R 3.44428647676

/// tabulated values for the heigt of the Ziggurat levels
static const double ytab[128] = {
  1, 0.963598623011, 0.936280813353, 0.913041104253,
  0.892278506696, 0.873239356919, 0.855496407634, 0.838778928349,
  0.822902083699, 0.807732738234, 0.793171045519, 0.779139726505,
  0.765577436082, 0.752434456248, 0.739669787677, 0.727249120285,
  0.715143377413, 0.703327646455, 0.691780377035, 0.68048276891,
  0.669418297233, 0.65857233912, 0.647931876189, 0.637485254896,
  0.62722199145, 0.617132611532, 0.607208517467, 0.597441877296,
  0.587825531465, 0.578352913803, 0.569017984198, 0.559815170911,
  0.550739320877, 0.541785656682, 0.532949739145, 0.524227434628,
  0.515614886373, 0.507108489253, 0.498704867478, 0.490400854812,
  0.482193476986, 0.47407993601, 0.466057596125, 0.458123971214,
  0.450276713467, 0.442513603171, 0.434832539473, 0.427231532022,
  0.419708693379, 0.41226223212, 0.404890446548, 0.397591718955,
  0.390364510382, 0.383207355816, 0.376118859788, 0.369097692334,
  0.362142585282, 0.355252328834, 0.348425768415, 0.341661801776,
  0.334959376311, 0.328317486588, 0.321735172063, 0.31521151497,
  0.308745638367, 0.302336704338, 0.29598391232, 0.289686497571,
  0.283443729739, 0.27725491156, 0.271119377649, 0.265036493387,
  0.259005653912, 0.253026283183, 0.247097833139, 0.241219782932,
  0.235391638239, 0.229612930649, 0.223883217122, 0.218202079518,
  0.212569124201, 0.206983981709, 0.201446306496, 0.195955776745,
  0.190512094256, 0.185114984406, 0.179764196185, 0.174459502324,
  0.169200699492, 0.1639876086, 0.158820075195, 0.153697969964,
  0.148621189348, 0.143589656295, 0.138603321143, 0.133662162669,
  0.128766189309, 0.123915440582, 0.119109988745, 0.114349940703,
  0.10963544023, 0.104966670533, 0.100343857232, 0.0957672718266,
  0.0912372357329, 0.0867541250127, 0.082318375932, 0.0779304915295,
  0.0735910494266, 0.0693007111742, 0.065060233529, 0.0608704821745,
  0.056732448584, 0.05264727098, 0.0486162607163, 0.0446409359769,
  0.0407230655415, 0.0368647267386, 0.0330683839378, 0.0293369977411,
  0.0256741818288, 0.0220844372634, 0.0185735200577, 0.0151490552854,
  0.0118216532614, 0.00860719483079, 0.00553245272614, 0.00265435214565
};

/// tabulated values for 2^24 times x[i]/x[i+1],
/// used to accept for U*x[i+1]<=x[i] without any floating point operations
static const unsigned long ktab[128] = {
  0, 12590644, 14272653, 14988939,
  15384584, 15635009, 15807561, 15933577,
  16029594, 16105155, 16166147, 16216399,
  16258508, 16294295, 16325078, 16351831,
  16375291, 16396026, 16414479, 16431002,
  16445880, 16459343, 16471578, 16482744,
  16492970, 16502368, 16511031, 16519039,
  16526459, 16533352, 16539769, 16545755,
  16551348, 16556584, 16561493, 16566101,
  16570433, 16574511, 16578353, 16581977,
  16585398, 16588629, 16591685, 16594575,
  16597311, 16599901, 16602354, 16604679,
  16606881, 16608968, 16610945, 16612818,
  16614592, 16616272, 16617861, 16619363,
  16620782, 16622121, 16623383, 16624570,
  16625685, 16626730, 16627708, 16628619,
  16629465, 16630248, 16630969, 16631628,
  16632228, 16632768, 16633248, 16633671,
  16634034, 16634340, 16634586, 16634774,
  16634903, 16634972, 16634980, 16634926,
  16634810, 16634628, 16634381, 16634066,
  16633680, 16633222, 16632688, 16632075,
  16631380, 16630598, 16629726, 16628757,
  16627686, 16626507, 16625212, 16623794,
  16622243, 16620548, 16618698, 16616679,
  16614476, 16612071, 16609444, 16606571,
  16603425, 16599973, 16596178, 16591995,
  16587369, 16582237, 16576520, 16570120,
  16562917, 16554758, 16545450, 16534739,
  16522287, 16507638, 16490152, 16468907,
  16442518, 16408804, 16364095, 16301683,
  16207738, 16047994, 15704248, 15472926
};

/// tabulated values of 2^{-24}*x[i]
static const double wtab[128] = {
  1.62318314817e-08, 2.16291505214e-08, 2.54246305087e-08, 2.84579525938e-08,
  3.10340022482e-08, 3.33011726243e-08, 3.53439060345e-08, 3.72152672658e-08,
  3.8950989572e-08, 4.05763964764e-08, 4.21101548915e-08, 4.35664624904e-08,
  4.49563968336e-08, 4.62887864029e-08, 4.75707945735e-08, 4.88083237257e-08,
  5.00063025384e-08, 5.11688950428e-08, 5.22996558616e-08, 5.34016475624e-08,
  5.44775307871e-08, 5.55296344581e-08, 5.65600111659e-08, 5.75704813695e-08,
  5.85626690412e-08, 5.95380306862e-08, 6.04978791776e-08, 6.14434034901e-08,
  6.23756851626e-08, 6.32957121259e-08, 6.42043903937e-08, 6.51025540077e-08,
  6.59909735447e-08, 6.68703634341e-08, 6.77413882848e-08, 6.8604668381e-08,
  6.94607844804e-08, 7.03102820203e-08, 7.11536748229e-08, 7.1991448372e-08,
  7.2824062723e-08, 7.36519550992e-08, 7.44755422158e-08, 7.52952223703e-08,
  7.61113773308e-08, 7.69243740467e-08, 7.77345662086e-08, 7.85422956743e-08,
  7.93478937793e-08, 8.01516825471e-08, 8.09539758128e-08, 8.17550802699e-08,
  8.25552964535e-08, 8.33549196661e-08, 8.41542408569e-08, 8.49535474601e-08,
  8.57531242006e-08, 8.65532538723e-08, 8.73542180955e-08, 8.8156298059e-08,
  8.89597752521e-08, 8.97649321908e-08, 9.05720531451e-08, 9.138142487e-08,
  9.21933373471e-08, 9.30080845407e-08, 9.38259651738e-08, 9.46472835298e-08,
  9.54723502847e-08, 9.63014833769e-08, 9.71350089201e-08, 9.79732621669e-08,
  9.88165885297e-08, 9.96653446693e-08, 1.00519899658e-07, 1.0138063623e-07,
  1.02247952126e-07, 1.03122261554e-07, 1.04003996769e-07, 1.04893609795e-07,
  1.05791574313e-07, 1.06698387725e-07, 1.07614573423e-07, 1.08540683296e-07,
  1.09477300508e-07, 1.1042504257e-07, 1.11384564771e-07, 1.12356564007e-07,
  1.13341783071e-07, 1.14341015475e-07, 1.15355110887e-07, 1.16384981291e-07,
  1.17431607977e-07, 1.18496049514e-07, 1.19579450872e-07, 1.20683053909e-07,
  1.21808209468e-07, 1.2295639141e-07, 1.24129212952e-07, 1.25328445797e-07,
  1.26556042658e-07, 1.27814163916e-07, 1.29105209375e-07, 1.30431856341e-07,
  1.31797105598e-07, 1.3320433736e-07, 1.34657379914e-07, 1.36160594606e-07,
  1.37718982103e-07, 1.39338316679e-07, 1.41025317971e-07, 1.42787873535e-07,
  1.44635331499e-07, 1.4657889173e-07, 1.48632138436e-07, 1.50811780719e-07,
  1.53138707402e-07, 1.55639532047e-07, 1.58348931426e-07, 1.61313325908e-07,
  1.64596952856e-07, 1.68292495203e-07, 1.72541128694e-07, 1.77574279496e-07,
  1.83813550477e-07, 1.92166040885e-07, 2.05295471952e-07, 2.22600839893e-07
};

//------------------------------------------------------------------------------
// Rare case of gaussian() (about 1 % of numbers): x = j*wtab[i] lies outside
// the rectangle i of the ziggurat, so test it against the edge of the gaussian
// (i < 127), or draw a new x from the tail (i = 127). Returns true if x is
// accepted (x may be changed). Kept in its own function so that the common case
// in gaussian() is small enough for the compiler to inline into gaussian_fill().
// Not static on purpose: a static function with one caller is always inlined
// back into gaussian(), which then becomes too large to inline itself.
//------------------------------------------------------------------------------
bool ziggurat_edge(const unsigned long i, double& x){
  double y;
  if (i<127) {
    double  y0, y1;
    y0 = ytab[i];
    y1 = ytab[i+1];
    y = y1+(y0-y1)*mtrandom::grnd();
  } else {
    x = PARAM_R - log(1.0-mtrandom::grnd())/PARAM_R;
    y = exp(-PARAM_R*(x-0.5*PARAM_R))*mtrandom::grnd();
  }
  return (y < exp(-0.5*x*x));
}

//------------------------------------------------------------------------------
// Sign of the ziggurat number from bit 7 of U: +1 if set, -1 otherwise. Computed
// without a branch: the bit is random, so a branch (GCC on x86 compiled
// "sign ? x : -x" to one) is mispredicted half the time. Multiplying by +-1 is
// exact, so the numbers are unchanged.
//------------------------------------------------------------------------------
static inline double ziggurat_sign(const unsigned long U){
  return double(int((U >> 6) & 2) - 1);
}

//------------------------------------------------------------------------------
// Rare case of the ziggurat (about 1 % of numbers): U was not accepted in the
// common case, so test the edge and, if rejected, start again with further
// numbers from grnd. Not static on purpose, so that it is not inlined into the
// loops of gaussian_fill() (see ziggurat_edge).
//------------------------------------------------------------------------------
double ziggurat_rare(unsigned long U){
  unsigned long  sign, i, j;
  double  x;

  i = U & 0x0000007F;
  sign = U & 0x00000080;
  j = U>>8;
  x = j*wtab[i];

  while (1) {
    if (ziggurat_edge(i, x)) break;
    U = mtrandom::grnd.i32();
    i = U & 0x0000007F;    /* 7 bit to choose the step */
    sign = U & 0x00000080; /* 1 bit for the sign */
    j = U>>8;        /* 24 bit for the x-value */
    x = j*wtab[i];
    if (j < ktab[i])  break;
  }
  return  sign ? x : -x;
}

//------------------------------------------------------------------------------
// Ziggurat starting from the 32-bit number U: the common case (about 99 % of
// numbers) is small enough to inline into the loops of gaussian_fill(). Draws
// the same numbers in the same order as the original gaussian(), which took U
// from grnd itself.
//------------------------------------------------------------------------------
static inline double ziggurat(const unsigned long U){
  const unsigned long i = U & 0x0000007F;    /* 7 bit to choose the step */
  const unsigned long j = U>>8;              /* 24 bit for the x-value */
  if (j < ktab[i]) return ziggurat_sign(U)*(j*wtab[i]);   /* bit 7 for the sign */
  return ziggurat_rare(U);
}

double gaussian(){
  return ziggurat(mtrandom::grnd.i32());
}

//------------------------------------------------------------------------------
// Fills array[0] ... array[n-1] with gaussian random numbers (mean 0, unit
// variance) from the single sequence grnd. Gives exactly the same numbers in
// the same order as calling gaussian() n times, but because the loop is in the
// same file as gaussian() the compiler can inline it, which avoids a function
// call for every number (used for the thermal fields every time step). The
// algorithm of grnd is tested once, outside the loop, so that each loop calls
// its generator inline.
//------------------------------------------------------------------------------
void gaussian_fill(double* array, const int n){
   const generator_t generator = mtrandom::grnd.get_generator();
   if(generator == generator_t::mersenne_twister){
      for(int i = 0; i < n; i++) array[i] = ziggurat(mtrandom::grnd.mt_i32());
   }
   else if(generator == generator_t::xoshiro256plus){
      for(int i = 0; i < n; i++) array[i] = ziggurat(mtrandom::grnd.xoshiro_i32());
   }
   else{
      for(int i = 0; i < n; i++) array[i] = ziggurat(mtrandom::grnd.philox_i32());
   }
}

//------------------------------------------------------------------------------
// Thermal noise keyed by atom and step (see hdr/random.hpp)
//
// The numbers of one atom in one step come from a short sequence of Philox
// blocks: block t has the counter (key, step) with t in the top byte of its
// last word, and Philox key (integration seed, 0). Each gaussian number takes
// the next 32-bit word of the sequence for the ziggurat, and the rare edge test
// takes its uniform numbers from the following words. Usually words 0, 1 and 2
// of block 0 are all accepted (97 % of atoms), so one Philox evaluation gives
// the three numbers.
//------------------------------------------------------------------------------
bool keyed_thermal_noise = false;
uint64_t thermal_step = 0;

// a short sequence of Philox words for one atom and step
struct keyed_sequence_t {
   uint32_t counter[4];
   uint32_t key[2];
   uint32_t word[4];
   int next;        // next word of the current block
   uint32_t block;  // number of the current block
};

uint32_t keyed_next_word(keyed_sequence_t& s){
   if(s.next == 4){
      s.block++;
      const uint32_t c[4] = {s.counter[0], s.counter[1], s.counter[2], s.counter[3] ^ (s.block << 24)};
      philox4x32_10(c, s.key, s.word);
      s.next = 0;
   }
   return s.word[s.next++];
}

double keyed_uniform(keyed_sequence_t& s){
   return static_cast<double>(keyed_next_word(s)) * (1. / 4294967296.); // [0,1) as grnd()
}

// one gaussian number from the sequence: the ziggurat with the edge test of ziggurat_edge()
double keyed_gaussian(keyed_sequence_t& s){
   while(1){
      const uint32_t U = keyed_next_word(s);
      const unsigned long i = U & 0x0000007F;
      const unsigned long sign = U & 0x00000080;
      const unsigned long j = U>>8;
      double x = j*wtab[i];
      if(j >= ktab[i]){
         double y;
         if(i < 127){
            y = ytab[i+1] + (ytab[i] - ytab[i+1])*keyed_uniform(s);
         }
         else{
            x = PARAM_R - log(1.0 - keyed_uniform(s))/PARAM_R;
            y = exp(-PARAM_R*(x - 0.5*PARAM_R))*keyed_uniform(s);
         }
         if(y >= exp(-0.5*x*x)) continue; // rejected: start again with the next word
      }
      return sign ? x : -x;
   }
}

// rare case: the three numbers of an atom from its whole sequence (not inlined into the loop below)
void keyed_gaussians_rare(const uint32_t c[4], const uint32_t k[2], double& gx, double& gy, double& gz){
   keyed_sequence_t s;
   for(int i = 0; i < 4; i++) s.counter[i] = c[i];
   s.key[0] = k[0];
   s.key[1] = k[1];
   philox4x32_10(c, k, s.word);
   s.next = 0;
   s.block = 0;
   gx = keyed_gaussian(s);
   gy = keyed_gaussian(s);
   gz = keyed_gaussian(s);
}

//------------------------------------------------------------------------------
// Fills x[a], y[a], z[a] for a = 0 ... n-1 with the gaussian numbers of the
// atoms with keys keys[a] in step thermal_step
//------------------------------------------------------------------------------
void keyed_gaussian_fill(double* x, double* y, double* z, const uint64_t* keys, const int n){

   const uint32_t k[2] = {uint32_t(integration_seed), 0u};
   const uint32_t step_lo = uint32_t(thermal_step);
   const uint32_t step_hi = uint32_t(thermal_step >> 32);

   // Atoms are done in blocks: first the Philox words of every atom of the
   // block, in a loop without branches that the compiler can vectorise (several
   // atoms at once), then the ziggurat, which needs branches. The block's
   // words (3 kB) stay in the L1 cache between the two loops.
   const int block_size = 256;
   uint32_t w0[block_size], w1[block_size], w2[block_size];

   for(int first = 0; first < n; first += block_size){

      const int m = (n - first < block_size) ? n - first : block_size;

      // Philox4x32-10 of counter (key lo, key hi, step lo, step hi), as philox4x32_10()
      VECTORISE_ATOM_LOOP
      for(int b = 0; b < m; b++){
         uint32_t c0 = uint32_t(keys[first + b]);
         uint32_t c1 = uint32_t(keys[first + b] >> 32);
         uint32_t c2 = step_lo;
         uint32_t c3 = step_hi;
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
            k0 += 0x9E3779B9u;
            k1 += 0xBB67AE85u;
         }
         w0[b] = c0;
         w1[b] = c1;
         w2[b] = c2;
      }

      // ziggurat: common case, words 0, 1 and 2 all accepted (97 % of atoms)
      for(int b = 0; b < m; b++){
         const int a = first + b;
         const unsigned long i0 = w0[b] & 0x7F, j0 = w0[b] >> 8;
         const unsigned long i1 = w1[b] & 0x7F, j1 = w1[b] >> 8;
         const unsigned long i2 = w2[b] & 0x7F, j2 = w2[b] >> 8;
         if(j0 < ktab[i0] && j1 < ktab[i1] && j2 < ktab[i2]){
            x[a] = ziggurat_sign(w0[b])*(j0*wtab[i0]);
            y[a] = ziggurat_sign(w1[b])*(j1*wtab[i1]);
            z[a] = ziggurat_sign(w2[b])*(j2*wtab[i2]);
         }
         else{
            const uint32_t c[4] = {uint32_t(keys[a]), uint32_t(keys[a] >> 32), step_lo, step_hi};
            keyed_gaussians_rare(c, k, x[a], y[a], z[a]);
         }
      }

   }

}

/// Overloaded gaussian function taking custom random generator
double gaussianc(MTRand& grnd){
  unsigned long  U, sign, i, j;
  double  x, y;

  while (1) {
    U = grnd.i32();
    i = U & 0x0000007F;    /* 7 bit to choose the step */
    sign = U & 0x00000080; /* 1 bit for the sign */
    j = U>>8;        /* 24 bit for the x-value */

    x = j*wtab[i];
    if (j < ktab[i])  break;

    if (i<127) {
      double  y0, y1;
      y0 = ytab[i];
      y1 = ytab[i+1];
      y = y1+(y0-y1)*grnd();
    } else {
      x = PARAM_R - log(1.0-grnd())/PARAM_R;
      y = exp(-PARAM_R*(x-0.5*PARAM_R))*grnd();
    }
    if (y < exp(-0.5*x*x))  break;
  }
  return  sign ? x : -x;
}

} // end of namespace random

