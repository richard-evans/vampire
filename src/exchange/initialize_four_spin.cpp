//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Mara Strungaru 2023, Richard F L Evans 2026. All rights reserved.
//
//   Email: mara.strungaru@york.ac.uk
//
//------------------------------------------------------------------------------
//

// C++ standard library headers
#include <cmath>
#include <cstdint>
#include <sstream>

// Vampire headers
#include "atoms.hpp"
#include "errors.hpp"
#include "exchange.hpp"
#include "material.hpp"
#include "vio.hpp"
#include "vmpi.hpp"

// exchange module headers
#include "internal.hpp"

namespace exchange{

namespace internal{

//------------------------------------------------------------------------------
// A quartet seen from one of its atoms: the other three atoms and their
// position vectors relative to that atom (Angstroms)
//------------------------------------------------------------------------------
struct quartet_t{
   int atom[3];
   double v[3][3];
};

//------------------------------------------------------------------------------
// True if distance d matches the shell distance target (relative tolerance)
//------------------------------------------------------------------------------
bool four_spin_distance_matches(const double d, const double target){
   return std::abs(d - target) <= 1.0e-3 * target;
}

//------------------------------------------------------------------------------
// Distance between two points given by vectors a and b
//------------------------------------------------------------------------------
double four_spin_separation(const neighbours::vector_t& a, const neighbours::vector_t& b){
   const double dx = a.x - b.x;
   const double dy = a.y - b.y;
   const double dz = a.z - b.z;
   return std::sqrt(dx*dx + dy*dy + dz*dz);
}

//------------------------------------------------------------------------------
// True if two quartets (seen from the same atom) are the same quartet, ie the
// same three relative vectors in any order. Comparing vectors, not atom ids,
// keeps quartets that are distinct periodic images of the same atoms.
//------------------------------------------------------------------------------
bool same_quartet(const quartet_t& a, const quartet_t& b, const double tol){
   for(int p = 0; p < 3; p++){
      bool found = false;
      for(int q = 0; q < 3; q++){
         if(std::abs(a.v[p][0] - b.v[q][0]) <= tol &&
            std::abs(a.v[p][1] - b.v[q][1]) <= tol &&
            std::abs(a.v[p][2] - b.v[q][2]) <= tol) found = true;
      }
      if(!found) return false;
   }
   return true;
}

//------------------------------------------------------------------------------
// Symmetrised four-spin constant (Joules) for a pair of materials
//------------------------------------------------------------------------------
double pair_four_spin_constant(const int ma, const int mb){
   return 0.5 * (internal::mp[ma].fs[mb] + internal::mp[mb].fs[ma]);
}

//------------------------------------------------------------------------------
// Function to find the four-spin quartets of every atom
//------------------------------------------------------------------------------
//
// A quartet is a centre atom c with three leaf atoms at distance d1 from c
// (exchange:four-spin-cutoff-1) that are at distance d2 from each other
// (exchange:four-spin-cutoff-2). Its energy is
//
//    E_q = -(D_q/3) [ (S1.S2)(S3.S4) + (S1.S3)(S2.S4) + (S1.S4)(S2.S3) ]
//
// which is symmetric in its four atoms. D_q is the mean of the symmetrised
// material constants (four-spin-constant) over the three centre-leaf pairs
// (over all six pairs when d1 = d2 and every atom is a centre).
//
// Each atom gets a list (CSR) of every quartet it belongs to, as centre and
// as leaf, found from its own neighbour vectors so that periodic boundaries
// and the MPI halo are already accounted for. Halo atoms have no neighbours
// and so no quartets. The neighbour list must reach max(d1, d2).
//
// Stored per entry: the other three atoms and D_q / mu_s(i) (Tesla).
//------------------------------------------------------------------------------
void initialize_four_spin_exchange(std::vector<std::vector <neighbours::neighbour_t> >& cneighbourlist,
                                   std::vector<std::vector <neighbours::vector_t> >& cvectors){

   // if four spin exchange is not needed then do nothing
   if(!exchange::four_spin) return;

   const double d1 = internal::fs_cutoff_1;
   const double d2 = internal::fs_cutoff_2;

   if(d1 <= 0.0 || d2 <= 0.0){
      err::fatal("Four-spin exchange needs both shell distances: set exchange:four-spin-cutoff-1 "
                 "(centre-leaf distance) and exchange:four-spin-cutoff-2 (leaf-leaf distance) in the input file");
   }

   const bool tetrahedral = four_spin_distance_matches(d1, d2); // d1 = d2: all four atoms are centres
   const double vtol = 1.0e-3 * d1; // tolerance for comparing vectors

   const int num_atoms = atoms::num_atoms;

   //---------------------------------------------------------------------------
   // Check that the neighbour list reaches both shells
   //---------------------------------------------------------------------------
   double max_range = 0.0;
   for(int i = 0; i < num_atoms; i++){
      for(size_t n = 0; n < cvectors[i].size(); n++){
         const double r = std::sqrt(cvectors[i][n].x*cvectors[i][n].x + cvectors[i][n].y*cvectors[i][n].y + cvectors[i][n].z*cvectors[i][n].z);
         if(r > max_range) max_range = r;
      }
   }
   #ifdef MPICF
      MPI_Allreduce(MPI_IN_PLACE, &max_range, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
   #endif

   const double needed = (d1 > d2) ? d1 : d2;
   if(max_range < needed * (1.0 - 1.0e-3)){
      std::stringstream msg;
      msg << "Four-spin exchange needs the neighbour list to reach " << needed << " A (the larger of "
          << "exchange:four-spin-cutoff-1 and -2), but the longest neighbour vector is " << max_range << " A. "
          << "Increase exchange:interaction-range for a built-in unit cell, or include pairs out to "
          << needed << " A (with zero exchange if needed) in the unit cell file";
      err::fatal(msg.str());
   }

   //---------------------------------------------------------------------------
   // Find the quartets of each atom
   //---------------------------------------------------------------------------
   four_spin_start_index.assign(num_atoms + 1, 0);
   four_spin_j.clear();
   four_spin_k.clear();
   four_spin_l.clear();
   four_spin_constant.clear();

   std::vector<quartet_t> found; // quartets of the current atom
   std::vector<int> shell_1;     // neighbours at d1
   std::vector<int> shell_2;     // neighbours at d2

   uint64_t num_entries = 0; // number of entries (atom-quartet pairs)
   int min_per_atom = -1;
   int max_per_atom = 0;

   for(int i = 0; i < num_atoms; i++){

      four_spin_start_index[i] = four_spin_j.size();

      const std::vector<neighbours::vector_t>& v = cvectors[i];
      const std::vector<neighbours::neighbour_t>& nl = cneighbourlist[i];

      // halo atoms have no neighbours
      if(nl.empty()) continue;

      shell_1.clear();
      shell_2.clear();
      for(size_t n = 0; n < nl.size(); n++){
         const double r = std::sqrt(v[n].x*v[n].x + v[n].y*v[n].y + v[n].z*v[n].z);
         if(four_spin_distance_matches(r, d1)) shell_1.push_back(n);
         if(four_spin_distance_matches(r, d2)) shell_2.push_back(n);
      }

      found.clear();
      std::vector<int> centre_of_found; // neighbour index of the centre (-1 if i)

      // i as centre: three leaves at d1 from i, at d2 from each other
      for(size_t a = 0; a < shell_1.size(); a++){
         for(size_t b = a + 1; b < shell_1.size(); b++){
            if(!four_spin_distance_matches(four_spin_separation(v[shell_1[a]], v[shell_1[b]]), d2)) continue;
            for(size_t c = b + 1; c < shell_1.size(); c++){
               if(!four_spin_distance_matches(four_spin_separation(v[shell_1[a]], v[shell_1[c]]), d2)) continue;
               if(!four_spin_distance_matches(four_spin_separation(v[shell_1[b]], v[shell_1[c]]), d2)) continue;
               const int n3[3] = { shell_1[a], shell_1[b], shell_1[c] };
               quartet_t q;
               for(int p = 0; p < 3; p++){
                  q.atom[p] = nl[n3[p]].nn;
                  q.v[p][0] = v[n3[p]].x;
                  q.v[p][1] = v[n3[p]].y;
                  q.v[p][2] = v[n3[p]].z;
               }
               bool duplicate = false;
               for(size_t f = 0; f < found.size(); f++) if(same_quartet(q, found[f], vtol)) duplicate = true;
               if(!duplicate){
                  found.push_back(q);
                  centre_of_found.push_back(-1);
               }
            }
         }
      }

      // i as leaf: centre c at d1 from i; two other leaves at d2 from i and
      // from each other, and at d1 from c
      for(size_t c = 0; c < shell_1.size(); c++){
         const int nc = shell_1[c];
         for(size_t a = 0; a < shell_2.size(); a++){
            const int na = shell_2[a];
            if(na == nc) continue;
            if(!four_spin_distance_matches(four_spin_separation(v[na], v[nc]), d1)) continue;
            for(size_t b = a + 1; b < shell_2.size(); b++){
               const int nb = shell_2[b];
               if(nb == nc) continue;
               if(!four_spin_distance_matches(four_spin_separation(v[nb], v[nc]), d1)) continue;
               if(!four_spin_distance_matches(four_spin_separation(v[na], v[nb]), d2)) continue;
               const int n3[3] = { nc, na, nb };
               quartet_t q;
               for(int p = 0; p < 3; p++){
                  q.atom[p] = nl[n3[p]].nn;
                  q.v[p][0] = v[n3[p]].x;
                  q.v[p][1] = v[n3[p]].y;
                  q.v[p][2] = v[n3[p]].z;
               }
               bool duplicate = false;
               for(size_t f = 0; f < found.size(); f++) if(same_quartet(q, found[f], vtol)) duplicate = true;
               if(!duplicate){
                  found.push_back(q);
                  centre_of_found.push_back(nl[nc].nn);
               }
            }
         }
      }

      // store quartets with a non-zero constant
      const int mi = atoms::type_array[i];
      const double inv_mu_s = 1.0 / mp::material[mi].mu_s_SI;
      int count = 0;

      for(size_t f = 0; f < found.size(); f++){

         const int m[4] = { mi,
                            atoms::type_array[found[f].atom[0]],
                            atoms::type_array[found[f].atom[1]],
                            atoms::type_array[found[f].atom[2]] };

         double Dq = 0.0;
         if(tetrahedral){
            // every atom is a centre: mean over all six pairs
            for(int p = 0; p < 4; p++){
               for(int r = p + 1; r < 4; r++) Dq += pair_four_spin_constant(m[p], m[r]);
            }
            Dq = Dq / 6.0;
         }
         else{
            // mean over the three centre-leaf pairs
            int centre = 0; // position of the centre in m[]
            if(centre_of_found[f] >= 0){
               for(int p = 0; p < 3; p++) if(found[f].atom[p] == centre_of_found[f]) centre = p + 1;
            }
            for(int p = 0; p < 4; p++){
               if(p != centre) Dq += pair_four_spin_constant(m[centre], m[p]);
            }
            Dq = Dq / 3.0;
         }

         if(Dq == 0.0) continue;

         four_spin_j.push_back(found[f].atom[0]);
         four_spin_k.push_back(found[f].atom[1]);
         four_spin_l.push_back(found[f].atom[2]);
         four_spin_constant.push_back(Dq * inv_mu_s);
         count++;

      }

      num_entries += count;
      if(count > max_per_atom) max_per_atom = count;
      if(min_per_atom < 0 || count < min_per_atom) min_per_atom = count;

   }

   four_spin_start_index[num_atoms] = four_spin_j.size();

   if(min_per_atom < 0) min_per_atom = 0;

   #ifdef MPICF
      MPI_Allreduce(MPI_IN_PLACE, &num_entries,  1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &max_per_atom, 1, MPI_INT,      MPI_MAX, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &min_per_atom, 1, MPI_INT,      MPI_MIN, MPI_COMM_WORLD);
   #endif

   if(num_entries == 0){
      std::stringstream msg;
      msg << "Four-spin exchange is enabled but no quartets were found with exchange:four-spin-cutoff-1 = " << d1
          << " A (centre-leaf) and exchange:four-spin-cutoff-2 = " << d2 << " A (leaf-leaf), or every quartet has a zero "
          << "material:four-spin-constant. Check the shell distances against the crystal structure";
      err::fatal(msg.str());
   }

   zlog << zTs() << "Four-spin exchange: " << num_entries / 4 << " quartets, " << min_per_atom << " - " << max_per_atom
        << " per atom (centre-leaf distance " << d1 << " A, leaf-leaf distance " << d2 << " A)" << std::endl;

   return;

}

} // end of internal namespace
} // end of exchange namespace
