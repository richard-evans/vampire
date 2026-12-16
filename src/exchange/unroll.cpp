//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Richard F L Evans 2017. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//

// C++ standard library headers

// Vampire headers
#include "atoms.hpp"
#include "errors.hpp"
#include "exchange.hpp"
#include "unitcell.hpp"
#include "vio.hpp"

// exchange module headers
#include "internal.hpp"

namespace exchange{

   namespace internal{

   //----------------------------------------------------------------------------
   // Function to unroll neighbour list into 1D
   //----------------------------------------------------------------------------
   void unroll_exchange_interactions(std::vector<std::vector <neighbours::neighbour_t> >& bilinear){

      //-------------------------------------------------------------------------
      // The built-in DMI, Kitaev and bond anisotropy interactions add a tensor to the exchange of
      // each neighbour pair i-j, and so need the tensorial form of exchange with
      // one tensor for each neighbour. Normalised exchange is always unrolled
      // for each neighbour, while exchange given in absolute units in the unit
      // cell file is unrolled for each neighbour here, keeping all components
      // of the unit cell exchange tensor.
      //-------------------------------------------------------------------------
      if(internal::enable_dmi || internal::enable_kitaev || internal::enable_bond_anisotropy){
         internal::exchange_type = exchange::tensorial;
         if(!internal::use_material_exchange_constants){
            unroll_absolute_exchange_interactions_per_neighbour();
            return;
         }
      }

      // if normalised exchange is to be used (taking values from exchange matrix
      // defined in the material file), then unroll normalised interactions
      if(internal::use_material_exchange_constants){
         unroll_normalised_exchange_interactions(bilinear);
         return;
      }

      // temporary class variables
      zval_t tmp_zval;
      zvec_t tmp_zvec;
      zten_t tmp_zten;

      switch(internal::exchange_type){

         case exchange::isotropic:
            std::cout << "Using isotropic form of exchange interaction with " << cs::unit_cell.bilinear.interaction.size() << " total interactions." << std::endl;
            zlog << zTs() << "Unrolled exchange template requires " << 1.0*double(cs::unit_cell.bilinear.interaction.size())*double(sizeof(double))*1.0e-6 << "MB RAM" << std::endl;
            // unroll isotopic interactions
            atoms::i_exchange_list.reserve(cs::unit_cell.bilinear.interaction.size());
            for(unsigned int i=0;i<cs::unit_cell.bilinear.interaction.size();i++){
               int iatom = cs::unit_cell.bilinear.interaction[i].i;
               int imat = cs::unit_cell.atom[iatom].mat;
               atoms::i_exchange_list.push_back(tmp_zval);
               atoms::i_exchange_list[i].Jij = cs::unit_cell.bilinear.interaction[i].Jij[0][0]/mp::material[imat].mu_s_SI;
            }
            break;

         case exchange::vectorial:
            std::cout << "Using vectorial form of exchange interaction with " << cs::unit_cell.bilinear.interaction.size() << " total interactions." << std::endl;
            zlog << zTs() << "Unrolled exchange template requires " << 3.0*double(cs::unit_cell.bilinear.interaction.size())*double(sizeof(double))*1.0e-6 << "MB RAM" << std::endl;
            // unroll isotopic interactions
            atoms::v_exchange_list.reserve(cs::unit_cell.bilinear.interaction.size());
            for(unsigned int i=0;i<cs::unit_cell.bilinear.interaction.size();i++){
               int iatom = cs::unit_cell.bilinear.interaction[i].i;
               int imat = cs::unit_cell.atom[iatom].mat;
               atoms::v_exchange_list.push_back(tmp_zvec);
               atoms::v_exchange_list[i].Jij[0] = cs::unit_cell.bilinear.interaction[i].Jij[0][0]/mp::material[imat].mu_s_SI;
               atoms::v_exchange_list[i].Jij[1] = cs::unit_cell.bilinear.interaction[i].Jij[1][1]/mp::material[imat].mu_s_SI;
               atoms::v_exchange_list[i].Jij[2] = cs::unit_cell.bilinear.interaction[i].Jij[2][2]/mp::material[imat].mu_s_SI;
            }
            break;

         case exchange::tensorial:
            std::cout << "Using tensorial form of exchange interaction with " << cs::unit_cell.bilinear.interaction.size() << " total interactions." << std::endl;
            zlog << zTs() << "Unrolled exchange template requires " << 9.0*double(cs::unit_cell.bilinear.interaction.size())*double(sizeof(double))*1.0e-6 << "MB RAM" << std::endl;
            // unroll isotopic interactions
            atoms::t_exchange_list.reserve(cs::unit_cell.bilinear.interaction.size());
            for(unsigned int i=0;i<cs::unit_cell.bilinear.interaction.size();i++){
               int iatom = cs::unit_cell.bilinear.interaction[i].i;
               int imat = cs::unit_cell.atom[iatom].mat;
               atoms::t_exchange_list.push_back(tmp_zten);

               atoms::t_exchange_list[i].Jij[0][0] = cs::unit_cell.bilinear.interaction[i].Jij[0][0]/mp::material[imat].mu_s_SI;
               atoms::t_exchange_list[i].Jij[0][1] = cs::unit_cell.bilinear.interaction[i].Jij[0][1]/mp::material[imat].mu_s_SI;
               atoms::t_exchange_list[i].Jij[0][2] = cs::unit_cell.bilinear.interaction[i].Jij[0][2]/mp::material[imat].mu_s_SI;

               atoms::t_exchange_list[i].Jij[1][0] = cs::unit_cell.bilinear.interaction[i].Jij[1][0]/mp::material[imat].mu_s_SI;
               atoms::t_exchange_list[i].Jij[1][1] = cs::unit_cell.bilinear.interaction[i].Jij[1][1]/mp::material[imat].mu_s_SI;
               atoms::t_exchange_list[i].Jij[1][2] = cs::unit_cell.bilinear.interaction[i].Jij[1][2]/mp::material[imat].mu_s_SI;

               atoms::t_exchange_list[i].Jij[2][0] = cs::unit_cell.bilinear.interaction[i].Jij[2][0]/mp::material[imat].mu_s_SI;
               atoms::t_exchange_list[i].Jij[2][1] = cs::unit_cell.bilinear.interaction[i].Jij[2][1]/mp::material[imat].mu_s_SI;
               atoms::t_exchange_list[i].Jij[2][2] = cs::unit_cell.bilinear.interaction[i].Jij[2][2]/mp::material[imat].mu_s_SI;
            }
            break;

         default:
            terminaltextcolor(RED);
            std::cerr << "Error! - Unknown unit cell exchange type " << internal::exchange_type << "; unable to unroll exchenge template. Exiting" << std::endl;
            terminaltextcolor(WHITE);
            err::vexit();
            break;

      }

      return;

   }

   //----------------------------------------------------------------------------
   // Function to unroll exchange interactions given in absolute units (Joules)
   // in the unit cell file into the tensorial exchange list, with one tensor for
   // each neighbour. This is needed when the built-in DMI, Kitaev or bond anisotropy
   // interactions add a tensor to each neighbour pair. All nine components of
   // the unit cell exchange tensor are kept, normalised to mu_s^i.
   //----------------------------------------------------------------------------
   void unroll_absolute_exchange_interactions_per_neighbour(){

      // the material exchange matrix is not used for exchange in absolute units
      if(internal::bilinear_exchange_constants.get_max_materials() > 0){
         err::warning("Warning! The unit cell file gives exchange in absolute units (Joules), so material:exchange-matrix is ignored. "
                      "Use a normalised-* exchange type in the unit cell file for the exchange to be multiplied by the material exchange-matrix.");
      }

      std::cout << "Using tensorial form of exchange interaction with " << cs::unit_cell.bilinear.interaction.size() << " total interactions, unrolled for each neighbour." << std::endl;
      zlog << zTs() << "Unrolled exchange template requires " << 9.0*double(atoms::neighbour_list_array.size())*double(sizeof(double))*1.0e-6 << "MB RAM" << std::endl;

      // one zeroed tensor for each neighbour
      atoms::t_exchange_list.resize(atoms::neighbour_list_array.size());

      // loop over all interactions
      for(int atom = 0; atom < atoms::num_atoms; atom++){
         const int imaterial = atoms::type_array[atom];
         const double imus = 1.0 / mp::material[imaterial].mu_s_SI; // get inverse spin moment
         for(int nn = atoms::neighbour_list_start_index[atom]; nn <= atoms::neighbour_list_end_index[atom]; nn++){

            // get unit cell interaction id
            const int i = atoms::neighbour_interaction_type_array[nn];

            // set exchange tensor, normalising to mu_s^i
            for(int a = 0; a < 3; a++){
               for(int b = 0; b < 3; b++){
                  atoms::t_exchange_list[nn].Jij[a][b] = cs::unit_cell.bilinear.interaction[i].Jij[a][b] * imus;
               }
            }

            // reset interaction id to neighbour number
            atoms::neighbour_interaction_type_array[nn] = nn;

         } // end of neighbour loop
      } // end of atom loop

      return;

   }

} // end of internal namespace

} // end of exchange namespace
