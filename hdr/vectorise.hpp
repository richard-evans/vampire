//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2026. All rights reserved.
//
//------------------------------------------------------------------------------
//
#ifndef VECTORISE_H_
#define VECTORISE_H_

//------------------------------------------------------------------------------
// VECTORISE_ATOM_LOOP is placed on the line before a loop over atoms to tell
// the compiler that the loop is safe to vectorise (to work on several atoms at
// once): each iteration reads and writes only the array elements of its own
// atom, so the order of the iterations does not matter. The compiler cannot
// always prove this itself, because the arrays could in principle overlap.
//
//    VECTORISE_ATOM_LOOP
//    for(int atom = first; atom < last; atom++){ ... }
//
// Only use it for such loops: a loop where one atom reads values written for
// another atom (e.g. a sum over neighbours) would give wrong results.
//
// Each compiler has its own instruction for this; others ignore it.
//------------------------------------------------------------------------------
#if defined(__clang__)
   #define VECTORISE_ATOM_LOOP _Pragma("clang loop vectorize(assume_safety)")
#elif defined(__GNUC__)
   #define VECTORISE_ATOM_LOOP _Pragma("GCC ivdep")
#else
   #define VECTORISE_ATOM_LOOP
#endif

#endif // VECTORISE_H_
