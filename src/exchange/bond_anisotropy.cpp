//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Richard F L Evans and S Jenkins 2021. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//

// C++ standard library headers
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
   // Function to calculate bond anisotropy interactions, a directional two-ion
   // (compass or pseudo-dipolar) anisotropy along the bond direction e_ij.
   // This term was called Kitaev exchange in VAMPIRE 8.0 and earlier; the Kitaev
   // interaction, whose axis is normal to the i-k-j exchange plane, is computed
   // in kitaev.cpp.
   //
   //                                O --------- O
   //                                i    e_ij   j
   //
   // For neighbours i and j the energy is
   //
   //       E_ij = + K_ij (S_i . e_ij)(S_j . e_ij)
   //
   // where K_ij = material[i]:bond-anisotropy-constant[j] (Joules), so that K_ij > 0
   // favours antiparallel components of the spins along the bond, and K_ij < 0
   // parallel ones. This is the opposite sign to the bilinear exchange,
   // E = - J_ij S_i . S_j. The term is added to the exchange tensor of each
   // neighbour pair, which gives E = - S_i . J_ij . S_j, and so
   // J_ij -= K_ij e_ij e_ij^T / mu_s^i. Only bonds between magnetic atoms
   // within exchange:bond-anisotropy-cutoff-range are included.
   //
   //------------------------------------------------------------------------------
   void calculate_bond_anisotropy(std::vector<std::vector <neighbours::neighbour_t> >& cneighbourlist,
                         std::vector<std::vector <neighbours::vector_t> >& cvectors){

      // if bond anisotropy is not needed then do nothing
      if(!internal::enable_bond_anisotropy) return;

      // Print informative message to log file
      zlog << zTs() << "Calculating bond anisotropy interactions" << std::endl;

      // temporary tensor for calculating sum
      std::vector<double> tmp_tensor(9,0.0);

      // get cutoff range
      const double kcor = internal::bond_anisotropy_cutoff_range;
      const double cutoff_sq = kcor * kcor;

      unsigned int counter = 0;

      // number of i-j interactions with a non-zero bond anisotropy constant
      uint64_t num_bond_anisotropy_interactions = 0;

            // Loop over all atoms i
      for(uint64_t i=0; i < static_cast<uint64_t>(atoms::num_atoms); i++){

         // get material id for atom
         const unsigned int imat = atoms::type_array[i];

         // get inverse moment (for normalisation)
         const double i_mu_s = 1.0/mp::material[imat].mu_s_SI;

         // loop over all neighbours j
         for(unsigned int j = 0; j < cneighbourlist[i].size(); j++){

            // get atom number for neighbour i
            const unsigned int nj = cneighbourlist[i][j].nn;

            // get material id for j atom
            const unsigned int jmat = atoms::type_array[nj];

            // reinitialise bond anisotropy tensor for each i-j interaction, so that neighbours beyond the
            // bond anisotropy cutoff (and self interactions) add nothing
            for(int idx = 0; idx < 9; idx++) tmp_tensor[idx] = 0.0;

            // bond anisotropy acts only between pairs of magnetic atoms
            const bool magnetic_pair = mp::material[imat].non_magnetic == 0 &&
                                       mp::material[jmat].non_magnetic == 0;

            // ignore self interaction
            if(i != nj && magnetic_pair){

               // get atomic position vector i->j
               double eij[3]={cvectors[i][j].x, cvectors[i][j].y, cvectors[i][j].z};

               // get length of vector
               const double mod_eij_sq = eij[0]*eij[0] + eij[1]*eij[1] + eij[2]*eij[2];

               //ofile << i << "\t" << nj << std::endl <<
               //         "\t\teij: " << eij[0]/sqrt(mod_eij_sq) << "\t" << eij[1]/sqrt(mod_eij_sq) << "\t" << eij[2]/sqrt(mod_eij_sq) << std::endl;

               // check if that the bond length is less than cutoff range
               if( mod_eij_sq <= cutoff_sq){

                  // normalise to unit vector
                  const double inv_rij=1.0/sqrt(mod_eij_sq);

                  // normalise components to unit vector
                  for(int idx = 0; idx < 3; idx++){
                     eij[idx] = eij[idx] * inv_rij;
                  }

                  // Set pair bond anisotropy constant normalised to mu_s_i
                  const double Kij = exchange::internal::mp[imat].bond_anisotropy[jmat] * i_mu_s;
                  if(Kij != 0.0) num_bond_anisotropy_interactions++;

                  //---------------------------------------------------------------
                  //        Expression of bond anisotropy within the exchange tensor
                  //---------------------------------------------------------------
                  //
                  //       E = Kij (Si . e_ij)(Sj . e_ij)
                  //
                  //       Si . e_ij = Si[0]*eij[0] + Si[1]*eij[1] + Si[2]*eij[2]
                  //       Sj . e_ij = Sj[0]*eij[0] + Sj[1]*eij[1] + Sj[2]*eij[2]
                  //
                  // Exchange tensor format, E = - Si . J . Sj
                  //
                  //       Jab -= Kij * eij[a] * eij[b]
                  //
                  //---------------------------------------------------------------
                  //
                  tmp_tensor[0] -= Kij * eij[0]*eij[0]; // Kxx
                  tmp_tensor[1] -= Kij * eij[0]*eij[1]; // Kxy
                  tmp_tensor[2] -= Kij * eij[0]*eij[2]; // Kxz
                  tmp_tensor[3] -= Kij * eij[1]*eij[0]; // Kyx
                  tmp_tensor[4] -= Kij * eij[1]*eij[1]; // Kyy
                  tmp_tensor[5] -= Kij * eij[1]*eij[2]; // Kyz
                  tmp_tensor[6] -= Kij * eij[2]*eij[0]; // Kzx
                  tmp_tensor[7] -= Kij * eij[2]*eij[1]; // Kzy
                  tmp_tensor[8] -= Kij * eij[2]*eij[2]; // Kzz

               } // end of cutoff range if

            } // end of i!= j if

            //ofile << "-------------------" << std::endl;
            //std::cout << i << "\t" << nj << "\t" << imat << '\t' << jmat << '\t'<<
            //         tmp_tensor [0] << "\t" << tmp_tensor [1] << "\t" << tmp_tensor [2] << "\t" <<
            //         tmp_tensor [3] << "\t" << tmp_tensor [4] << "\t" << tmp_tensor [5] << "\t" <<
            //         tmp_tensor [6] << "\t" << tmp_tensor [7] << "\t" << tmp_tensor [8] << "\n" << std::endl;

            // save tensor for interaction i-j
            atoms::t_exchange_list[counter].Jij[0][0] += tmp_tensor [0];
            atoms::t_exchange_list[counter].Jij[0][1] += tmp_tensor [1];
            atoms::t_exchange_list[counter].Jij[0][2] += tmp_tensor [2];

            atoms::t_exchange_list[counter].Jij[1][0] += tmp_tensor [3];
            atoms::t_exchange_list[counter].Jij[1][1] += tmp_tensor [4];
            atoms::t_exchange_list[counter].Jij[1][2] += tmp_tensor [5];

            atoms::t_exchange_list[counter].Jij[2][0] += tmp_tensor [6];
            atoms::t_exchange_list[counter].Jij[2][1] += tmp_tensor [7];
            atoms::t_exchange_list[counter].Jij[2][2] += tmp_tensor [8];

            counter++; // increment interaction counter

         }

      } // end of atom loop

      // report the number of bond anisotropy interactions over all processors
      num_bond_anisotropy_interactions = vmpi::all_reduce_sum(num_bond_anisotropy_interactions);
      zlog << zTs() << "Generated " << num_bond_anisotropy_interactions << " bond anisotropy i-j interactions within the cutoff range of " << kcor << " A" << std::endl;

      if(num_bond_anisotropy_interactions == 0){
         std::stringstream message;
         message << "Warning! Bond anisotropy is enabled but no interactions were found within exchange:bond-anisotropy-cutoff-range = " << kcor
                 << " A, or every bond has a zero material:bond-anisotropy-constant. The bond anisotropy is therefore not working - try increasing the bond anisotropy cutoff range.";
         err::warning(message.str());
      }

      return;

   } // end of bond anisotropy initialisation

} // end of internal namespace

} // end of exchange namespace
