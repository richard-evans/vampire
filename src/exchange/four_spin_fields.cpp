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

// Vampire headers
#include "atoms.hpp"
#include "exchange.hpp"

// exchange module headers
#include "internal.hpp"

namespace exchange{

namespace internal{

//-----------------------------------------------------------------------------------------
// Function to calculate four-spin exchange fields for atoms start_index to end_index-1
//-----------------------------------------------------------------------------------------
// Each quartet q = {i, j, k, l} has energy
//
//    E_q = -(D_q/3) [ (Si.Sj)(Sk.Sl) + (Si.Sk)(Sj.Sl) + (Si.Sl)(Sj.Sk) ]
//
// so the field on atom i (Tesla) from each of its quartets is
//
//    H_i = -dE_q/dSi / mu_s(i) = (D_q / 3 mu_s(i)) [ Sj (Sk.Sl) + Sk (Sj.Sl) + Sl (Sj.Sk) ]
//
// four_spin_constant holds D_q / mu_s(i).
//-----------------------------------------------------------------------------------------
void four_spin_exchange_fields(const int start_index, // first atom for exchange interactions to be calculated
                               const int end_index,   // last +1 atom to be calculated
                               std::vector<double>& field_array_x, // field vectors for atoms
                               std::vector<double>& field_array_y,
                               std::vector<double>& field_array_z){

   const double one_third = 1.0 / 3.0;

   for(int atom = start_index; atom < end_index; ++atom){

      double hx = 0.0;
      double hy = 0.0;
      double hz = 0.0;

      for(int nn = four_spin_start_index[atom]; nn < four_spin_start_index[atom+1]; ++nn){

         const int j = four_spin_j[nn];
         const int k = four_spin_k[nn];
         const int l = four_spin_l[nn];

         const double sjx = atoms::x_spin_array[j];
         const double sjy = atoms::y_spin_array[j];
         const double sjz = atoms::z_spin_array[j];

         const double skx = atoms::x_spin_array[k];
         const double sky = atoms::y_spin_array[k];
         const double skz = atoms::z_spin_array[k];

         const double slx = atoms::x_spin_array[l];
         const double sly = atoms::y_spin_array[l];
         const double slz = atoms::z_spin_array[l];

         const double sk_dot_sl = skx*slx + sky*sly + skz*slz;
         const double sj_dot_sl = sjx*slx + sjy*sly + sjz*slz;
         const double sj_dot_sk = sjx*skx + sjy*sky + sjz*skz;

         const double D = one_third * four_spin_constant[nn];

         hx += D * (sjx*sk_dot_sl + skx*sj_dot_sl + slx*sj_dot_sk);
         hy += D * (sjy*sk_dot_sl + sky*sj_dot_sl + sly*sj_dot_sk);
         hz += D * (sjz*sk_dot_sl + skz*sj_dot_sl + slz*sj_dot_sk);

      }

      field_array_x[atom] += hx;
      field_array_y[atom] += hy;
      field_array_z[atom] += hz;

   }

   return;

}

} // end of internal namespace
} // end of exchange namespace
