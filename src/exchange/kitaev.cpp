//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Richard F L Evans 2026. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//

// C++ standard library headers
#include <cmath>
#include <fstream>
#include <iomanip>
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
   // Function to calculate mediated Kitaev exchange interactions
   //
   //                                    k
   //                                    o
   //                                  /   \
   //                                 /     \
   //                                O ----- O
   //                                i       j
   //
   // In the Kitaev materials (e.g. alpha-RuCl3, Na2IrO3, CrI3) the magnetic ions
   // i and j are coupled through shared ligands k (edge-sharing octahedra), and
   // the bond couples only the spin component along the axis normal to the
   // i-k-j exchange plane (Jackeli and Khaliullin, PRL 102, 017205 (2009)). For
   // each mediator k within exchange:kitaev-cutoff-range of both i and j the
   // Kitaev axis is
   //
   //       g_k = (r_ik x r_jk) / |r_ik x r_jk|
   //
   // (its sign is irrelevant) and the energy is
   //
   //       E_ij = + sum_k 1/2 K_ij(k) (S_i . g_k)(S_j . g_k)
   //
   // with K_ij(k) = sgn(K_ik) sqrt(|K_ik K_jk|) and K_ik the material constant
   // material[i]:kitaev-constant[k] (Joules) for the mediator material k. Each
   // mediator contributes one half, so that an ideal edge-sharing bond with two
   // ligands (which give the same axis) has E_ij = K S_i^g S_j^g, with K the
   // bond Kitaev constant quoted in the literature. K > 0 is antiferromagnetic,
   // the opposite sign to the bilinear exchange E = - J_ij S_i . S_j.
   //
   // The term is added to the exchange tensor of each neighbour pair, which gives
   // E = - S_i . J_ij . S_j, and so J_ij -= 1/2 K_ij(k) g_k g_k^T / mu_s^i. Since
   // K_ij(k) = K_ji(k) and g_k is the same for i->j and j->i, the tensor is
   // symmetric and reciprocal, provided that the mediator k is in the neighbour
   // lists of both i and j. The unit cell file must therefore contain the
   // interactions (J = 0 is fine) between the ligand and every magnetic atom
   // that touches it, in both directions.
   //
   // Only pairs of magnetic atoms are coupled; the mediator may be any material,
   // magnetic or not (non-magnetic = keep). Mediators collinear with i and j
   // (a 180 degree bond) define no Kitaev axis and are skipped.
   //
   //------------------------------------------------------------------------------
   void calculate_kitaev(std::vector<std::vector <neighbours::neighbour_t> >& cneighbourlist,
                         std::vector<std::vector <neighbours::vector_t> >& cvectors){

      // if kitaev is not needed then do nothing
      if(!internal::enable_kitaev) return;

      // Print informative message to log file
      zlog << zTs() << "Calculating mediated Kitaev interactions" << std::endl;

      // temporary tensor for calculating sum
      std::vector<double> tmp_tensor(9,0.0);

      // get cutoff range for i-k and j-k distances
      const double kcor = internal::kitaev_cutoff_range;
      const double cutoff_sq = kcor * kcor;

      // tolerance on |r_ik x r_jk| (unit vectors) below which a mediator is collinear with i and j
      const double collinear_tolerance = 1.0e-6;

      // counter for number of interactions i-j
      unsigned int counter = 0;

      // statistics
      uint64_t num_kitaev_bonds = 0;         // number of i-j interactions with at least one mediator
      uint64_t num_mediator_contributions = 0; // total number of mediator contributions
      uint64_t num_bonds_one_mediator = 0;    // number of i-j interactions with 1 mediator
      uint64_t num_bonds_two_mediators = 0;   // number of i-j interactions with 2 mediators
      uint64_t num_bonds_many_mediators = 0;  // number of i-j interactions with more than 2 mediators
      uint64_t num_collinear_mediators = 0;   // number of mediators with non-zero K skipped as collinear

      // optionally write Kitaev axis for each mediator to file (one file per process)
      std::ofstream ofile;
      if(internal::output_kitaev_axes){
         std::stringstream fname;
         fname << "kitaev-axes";
         if(vmpi::num_processors > 1) fname << "-" << vmpi::my_rank;
         fname << ".txt";
         ofile.open(fname.str().c_str());
         ofile << "# Kitaev axes g_k for each mediator k of the pair i-j, energy E = sum_ij sum_k 1/2 K_ij(k) (S_i . g_k)(S_j . g_k)\n";
         ofile << "# i j k mat_i mat_j mat_k rij_x rij_y rij_z rik_x rik_y rik_z gx gy gz Kij(J)\n";
         ofile << std::setprecision(10);
      }

      // Loop over all atoms i
      for(uint64_t i=0; i < static_cast<uint64_t>(atoms::num_atoms); i++){

         // get material id for atom
         const unsigned int imat = atoms::type_array[i];

         // get inverse moment (for normalisation)
         const double i_mu_s = 1.0/mp::material[imat].mu_s_SI;

         // loop over all neighbours j
         for(unsigned int j = 0; j < cneighbourlist[i].size(); j++){

            // get atom number for neighbour j
            const unsigned int nj = cneighbourlist[i][j].nn;

            // get material id for j atom
            const unsigned int jmat = atoms::type_array[nj];

            // reinitialise Kitaev tensor for each i-j interaction
            for(int idx = 0; idx < 9; idx++) tmp_tensor[idx] = 0.0;

            // number of mediators for this i-j interaction
            unsigned int num_mediators = 0;

            // Kitaev acts only between pairs of magnetic atoms - non-magnetic atoms
            // (e.g. ligands kept in the simulation) act only as mediators
            const bool magnetic_pair = mp::material[imat].non_magnetic == 0 &&
                                       mp::material[jmat].non_magnetic == 0;

            // ignore self interaction
            if(i != nj && magnetic_pair){

               // get atomic position vector i->j
               const double eij[3]={cvectors[i][j].x, cvectors[i][j].y, cvectors[i][j].z};

               // for each interaction j loop over all neighbours k of i to find mediators
               for(unsigned int k = 0; k < cneighbourlist[i].size(); k++){

                  // get atom number for neighbour k
                  const unsigned int nk = cneighbourlist[i][k].nn;

                  // mediator must differ from i and j
                  if(nk == nj || nk == i) continue;

                  // get atomic position vector i->k
                  double eik[3]={cvectors[i][k].x, cvectors[i][k].y, cvectors[i][k].z};
                  const double mod_eik_sq = eik[0]*eik[0] + eik[1]*eik[1] + eik[2]*eik[2];

                  // calculate ejk from vector addition eik - eij
                  double ejk[3]={eik[0] - eij[0], eik[1] - eij[1], eik[2] - eij[2]};
                  const double mod_ejk_sq = ejk[0]*ejk[0] + ejk[1]*ejk[1] + ejk[2]*ejk[2];

                  // check that both ik and jk are within the cutoff range
                  if( mod_eik_sq > cutoff_sq || mod_ejk_sq > cutoff_sq ) continue;

                  // get material id for k atom and the Kitaev constants for the mediator
                  const unsigned int kmat = atoms::type_array[nk];
                  const double Kik = exchange::internal::mp[imat].kitaev[kmat];
                  const double Kjk = exchange::internal::mp[jmat].kitaev[kmat];

                  // no interaction via this mediator
                  if(Kik * Kjk == 0.0) continue;

                  if(Kik * Kjk < 0.0){
                     std::stringstream message;
                     message << "Error! kitaev-constant of materials " << imat+1 << " and " << jmat+1 << " for mediator material " << kmat+1
                             << " have opposite signs: material[" << imat+1 << "]:kitaev-constant[" << kmat+1 << "] = " << Kik
                             << " and material[" << jmat+1 << "]:kitaev-constant[" << kmat+1 << "] = " << Kjk
                             << ". The Kitaev constants of one mediator must share a sign. Exiting.";
                     err::fatal(message.str());
                  }

                  // normalise to unit vectors
                  const double inv_rik = 1.0/sqrt(mod_eik_sq);
                  const double inv_rjk = 1.0/sqrt(mod_ejk_sq);
                  for(int idx = 0; idx < 3; idx++){
                     eik[idx] = eik[idx] * inv_rik;
                     ejk[idx] = ejk[idx] * inv_rjk;
                  }

                  // Kitaev axis normal to the i-k-j plane
                  double g[3] = { eik[1]*ejk[2] - eik[2]*ejk[1],
                                  eik[2]*ejk[0] - eik[0]*ejk[2],
                                  eik[0]*ejk[1] - eik[1]*ejk[0] };
                  const double mod_g = sqrt(g[0]*g[0] + g[1]*g[1] + g[2]*g[2]);

                  // a mediator collinear with i and j (180 degree bond) defines no Kitaev axis
                  if(mod_g < collinear_tolerance){
                     num_collinear_mediators++;
                     continue;
                  }
                  for(int idx = 0; idx < 3; idx++) g[idx] = g[idx] / mod_g;

                  // three-site pair constant (Joules)
                  const double Kij = (Kik < 0.0 ? -1.0 : 1.0) * sqrt(fabs(Kik * Kjk));

                  //---------------------------------------------------------------
                  //        Expression of Kitaev within the exchange tensor
                  //---------------------------------------------------------------
                  //
                  //       E = 1/2 Kij (Si . g)(Sj . g)
                  //
                  // Exchange tensor format, E = - Si . J . Sj
                  //
                  //       Jab -= 1/2 Kij * g[a] * g[b] / mu_s_i
                  //
                  //---------------------------------------------------------------
                  const double half_Kij = 0.5 * Kij * i_mu_s;
                  for(int a = 0; a < 3; a++){
                     for(int b = 0; b < 3; b++){
                        tmp_tensor[3*a+b] -= half_Kij * g[a] * g[b];
                     }
                  }

                  num_mediators++;

                  if(internal::output_kitaev_axes){
                     ofile << i << "\t" << nj << "\t" << nk << "\t" << imat+1 << "\t" << jmat+1 << "\t" << kmat+1 << "\t" <<
                              cvectors[i][j].x << "\t" << cvectors[i][j].y << "\t" << cvectors[i][j].z << "\t" <<
                              cvectors[i][k].x << "\t" << cvectors[i][k].y << "\t" << cvectors[i][k].z << "\t" <<
                              g[0] << "\t" << g[1] << "\t" << g[2] << "\t" << Kij << "\n";
                  }

               } // end of k neighbour loop

            } // end of i!= j if

            // record statistics for this i-j interaction
            if(num_mediators > 0){
               num_kitaev_bonds++;
               num_mediator_contributions += num_mediators;
               if(num_mediators == 1) num_bonds_one_mediator++;
               else if(num_mediators == 2) num_bonds_two_mediators++;
               else num_bonds_many_mediators++;
            }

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

      if(internal::output_kitaev_axes) ofile.close();

      // report statistics over all processors
      num_kitaev_bonds           = vmpi::all_reduce_sum(num_kitaev_bonds);
      num_mediator_contributions = vmpi::all_reduce_sum(num_mediator_contributions);
      num_bonds_one_mediator     = vmpi::all_reduce_sum(num_bonds_one_mediator);
      num_bonds_two_mediators    = vmpi::all_reduce_sum(num_bonds_two_mediators);
      num_bonds_many_mediators   = vmpi::all_reduce_sum(num_bonds_many_mediators);
      num_collinear_mediators    = vmpi::all_reduce_sum(num_collinear_mediators);

      zlog << zTs() << "Generated " << num_kitaev_bonds << " Kitaev i-j interactions (each bond counted from both atoms) from "
           << num_mediator_contributions << " mediator contributions within a mediator cutoff range of " << kcor << " A" << std::endl;
      zlog << zTs() << "   i-j interactions with 1 mediator: " << num_bonds_one_mediator
           << ", 2 mediators: " << num_bonds_two_mediators << ", more than 2 mediators: " << num_bonds_many_mediators << std::endl;
      zlog << zTs() << "   Collinear (180 degree) mediators skipped: " << num_collinear_mediators << std::endl;

      if(num_kitaev_bonds == 0){
         std::stringstream message;
         message << "Warning! Kitaev exchange is enabled but no i-j interactions have a mediator within exchange:kitaev-cutoff-range = " << kcor
                 << " A. The Kitaev exchange is therefore not working - check the cutoff range, that the mediator (ligand) atoms and their"
                 << " interactions with the magnetic atoms are in the unit cell file, and that material:kitaev-constant is set for the"
                 << " mediator material (it names the mediator, not the partner material; use material:bond-anisotropy-constant for the"
                 << " bond-directional anisotropy called kitaev-constant in VAMPIRE 8.0 and earlier).";
         err::warning(message.str());
      }

      if(num_collinear_mediators > 0){
         std::stringstream message;
         message << "Warning! " << num_collinear_mediators << " Kitaev mediators with a non-zero kitaev-constant are collinear with the"
                 << " magnetic atoms i and j (180 degree bond), which defines no Kitaev axis. These mediators were skipped.";
         err::warning(message.str());
      }

      return;

   } // end of kitaev initialisation

} // end of internal namespace

} // end of exchange namespace
