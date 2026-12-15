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

//-----------------------------------------------------------------------------------------
// Function to calculate the four-spin energy (Tesla) of atom i with spin (sx, sy, sz)
//-----------------------------------------------------------------------------------------
// Sum over every quartet q = {i, j, k, l} containing atom i of
//
//    E_q / mu_s(i) = -(D_q / 3 mu_s(i)) [ (Si.Sj)(Sk.Sl) + (Si.Sk)(Sj.Sl) + (Si.Sl)(Sj.Sk) ]
//
// E_q is linear in Si, so this is -Si.H_i with H_i the four-spin field. Each
// quartet appears in the lists of its four atoms, so the total energy is
// 1/4 of the sum of this energy (times mu_s) over all atoms.
//-----------------------------------------------------------------------------------------
double single_spin_four_spin_energy(const int atom, const double sx, const double sy, const double sz){

   if(!exchange::four_spin) return 0.0;

   double energy = 0.0;

   for(int nn = internal::four_spin_start_index[atom]; nn < internal::four_spin_start_index[atom+1]; ++nn){

      const int j = internal::four_spin_j[nn];
      const int k = internal::four_spin_k[nn];
      const int l = internal::four_spin_l[nn];

      const double sjx = atoms::x_spin_array[j];
      const double sjy = atoms::y_spin_array[j];
      const double sjz = atoms::z_spin_array[j];

      const double skx = atoms::x_spin_array[k];
      const double sky = atoms::y_spin_array[k];
      const double skz = atoms::z_spin_array[k];

      const double slx = atoms::x_spin_array[l];
      const double sly = atoms::y_spin_array[l];
      const double slz = atoms::z_spin_array[l];

      const double si_dot_sj = sx*sjx + sy*sjy + sz*sjz;
      const double si_dot_sk = sx*skx + sy*sky + sz*skz;
      const double si_dot_sl = sx*slx + sy*sly + sz*slz;
      const double sk_dot_sl = skx*slx + sky*sly + skz*slz;
      const double sj_dot_sl = sjx*slx + sjy*sly + sjz*slz;
      const double sj_dot_sk = sjx*skx + sjy*sky + sjz*skz;

      energy -= internal::four_spin_constant[nn] * (si_dot_sj*sk_dot_sl + si_dot_sk*sj_dot_sl + si_dot_sl*sj_dot_sk);

   }

   return energy / 3.0;

}

} // end of namespace
