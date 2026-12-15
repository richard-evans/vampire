//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Richard Evans 2022. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//
//
//======================================================================
//                         create_system_type
//   Subroutine to set system size and create desired crystal structure
//
//======================================================================

// C++ standard library headers
#include <string>
#include <sstream>
#include <iostream>
#include <cmath>
#include <cstdlib>
#include <vector>
#include <list>

// Vampire headers
#include "errors.hpp"
#include "create.hpp"
#include "grains.hpp"
#include "material.hpp"
#include "random.hpp"
#include "unitcell.hpp"
#include "vio.hpp"
#include "vmath.hpp"
#include "vmpi.hpp"

// Internal create header
#include "internal.hpp"

namespace create{

   //----------------------------------------
   // function prototypes
   //----------------------------------------

   int intermixing(std::vector<cs::catom_t> &);
   void dilute(std::vector<cs::catom_t> &);
   void fill(std::vector<cs::catom_t> &);
   void roughness(std::vector<cs::catom_t> &);

//======================================================================
//                         create_system_type
//   Subroutine to set system size and create desired crystal structure
//
//======================================================================
int create_system_type(std::vector<cs::catom_t> & catom_array){

   //----------------------------------------------------------
   // check calling of routine if error checking is activated
   //----------------------------------------------------------
   if(err::check==true){std::cout << "cs::create_system_type has been called" << std::endl;}

   //----------------------------------------
   // Local variables
   //----------------------------------------

   // Check for selection of materials by z-hright
   if(create::internal::select_material_by_z_height){

      // Check for interfacial roughness and call custom material assignment routine
      if(cs::interfacial_roughness) create::internal::roughness(catom_array);
      // Check for multilayer system and if required generate multilayers
      else if(cs::multilayers) cs::generate_multilayers(catom_array);
      // otherwise use standard layer algorithm
      else create::internal::layers(catom_array);

      // now add in fill atoms
      for( auto& atom : catom_array ){
         if(mp::material[atom.material].fill) atom.include = true;
      }

      // Delete unneeded atoms from layers for CSG operations; non-magnetic atoms to be removed
      // are kept until the shapes are cut, so that they are cut to the shapes and get their grain
      internal::clear_atoms(catom_array, false);

   }

   // Now unselect all atoms by default for particle shape cutting
   for( auto& atom : catom_array ) atom.include = false;

   //----------------------------------------------------------------------------------
   // Choose which system type to create
   //----------------------------------------------------------------------------------
   switch(cs::system_creation_flags[2]){
      case 0: // Isolated particle
         internal::particle(catom_array);
         break;

      case 1: // Cubic Particle Array
         internal::particle_array(catom_array);
         break;

      case 2: // Hexagonal Particle Array
         internal::hex_particle_array(catom_array);
         break;

      case 3: // Voronoi Granular Film
         grains::voronoi_film(catom_array);
         break;

      case 4: // Grain Growth Method
         //grain_growth(cs_num_atoms,cs_coord_array,particle_include_array,cs_atom_type_array);
         std::cerr << "Grain growth not yet implemented, exiting" << std::endl;
         err::vexit();
         break;

      case 5: // Agglomorate
         internal::agglomorate(catom_array);
         break;

      default:{
         err::fatal("Unknown system type requested in create module, exiting");
      }
   }

   // Apply an optional grain substructure before csg operations; a no-op
   // unless create:voronoi-grain-substructure was set (see
   // grains::voronoi_substructure()).
   grains::voronoi_substructure(catom_array);

   // call fill function to fill in void
   fill(catom_array);

   // call geometry function
   internal::geometry(catom_array);

   // call intermixing function - must be before alloy function
   intermixing(catom_array);

   // call alloy function
   create::internal::alloy(catom_array);

   // call dilution function
   dilute(catom_array);

   // Delete unneeded atoms and move non-magnetic atoms to be removed to the non-magnetic atom list
   create::internal::clear_atoms(catom_array, true);

   // Calculate final atomic composition
   create::internal::calculate_atomic_composition(catom_array);

   // For parallel check which processors have zero atoms
   #ifdef MPICF
      uint64_t num_atoms_check = 0;
      // if a processor has zero atoms then flag as 1 (0 has more than zero atoms)
      if(catom_array.size() == 0 ) num_atoms_check = 1;
      // Check globally for no errors
      MPI_Allreduce(MPI_IN_PLACE, &num_atoms_check, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
      // If error, determine which ranks have no atoms
      if( num_atoms_check > 0){
         std::vector<uint64_t> no_atoms(vmpi::num_processors, 0);
         if(catom_array.size() == 0 ) no_atoms[vmpi::my_rank] = 1;
         MPI_Allreduce( MPI_IN_PLACE , &no_atoms[0], vmpi::num_processors, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
         // generate error message
         std::stringstream message_stream;
         if(vmpi::my_rank == 0){
            message_stream << "Error! the following processes have zero atoms: ";
            for(int p=0; p < vmpi::num_processors; p++){
               if(no_atoms[p] == 1) message_stream << p << " ";
            }
            message_stream << ". All parallel processes must contain atoms - change system dimensions or add fill material!";
         }
         // Output error message to screen
         terminaltextcolor(RED);
            std::cout << "Error, no atoms generated on some processors for requested system shape - change system dimensions or add fill material!" << std::endl;
         terminaltextcolor(WHITE);
         // Exit without abort and nice error message
         err::v_parallel_all_exit(message_stream.str());
      }
   #else
      // Check for zero atoms generated
      if(catom_array.size()==0){
         err::fatal("Error, no atoms generated for requested system shape - increase system dimensions or reduce particle size!");
      }
   #endif

   return 0;
}

/*
int pop_template_2D(int** template_array_2D,int cs_num_atoms,int** cs_coord_array,int* particle_include_array,int* template_bounds){

   //====================================================================================
   //
   //                               pop_template_2D
   //
   //             Subroutine to map 2D template onto particles include array
   //
   //                         Version 0.2 R Evans 16/09/2008
   //
   //====================================================================================

   for(int atom=0;atom<cs_num_atoms;atom++){
      #ifdef MPICF
      int cx=cs_coord_array[atom][0]+mpi_create_variables::int_mpi_offset[0];
      int cy=cs_coord_array[atom][1]+mpi_create_variables::int_mpi_offset[1];
      #else
      int cx=cs_coord_array[atom][0];
      int cy=cs_coord_array[atom][1];
      #endif

      // Check for coords in template bounds
      if((cx>0) && (cx<template_bounds[0]) && (cy>0) && (cy<template_bounds[1])){
         if(template_array_2D[cx][cy]!=-1){
            particle_include_array[atom]=template_array_2D[cx][cy];
         }
      }
   }

   return 0;

}
*/
namespace internal{

//------------------------------------------------------------------------------
// Function to delete the atoms that are not included. With remove_non_magnetic,
// included atoms of non-magnetic materials to be removed (non-magnetic = remove)
// are also deleted and saved to the list of non-magnetic atoms; this must be done
// only once, after the shapes are cut and the grains assigned
//------------------------------------------------------------------------------
void clear_atoms(std::vector<cs::catom_t> & catom_array, const bool remove_non_magnetic){

   // check calling of routine if error checking is activated
   if(err::check==true){std::cout << "cs::clear_atoms has been called" << std::endl;}

   // Get original and new number of atoms
   const int num_atoms=catom_array.size();
   int num_included=0;
   for(int a=0;a<num_atoms;a++){
      const bool removed_non_magnetic = remove_non_magnetic && mp::material[catom_array[a].material].non_magnetic == 1;
      if(catom_array[a].include == true && !removed_non_magnetic) num_included++;
   }

   // Get total number of atoms contributing to the body volume, i.e. all the atoms generated within the body shape,
   // whether kept or removed, and magnetic atoms of fill materials, but not non-magnetic fill atoms
   create::num_total_atoms_non_filler = 0;
   for(int a=0;a<num_atoms;a++){
      const cs::catom_t& atom = catom_array[a];
      if(atom.include == true && (mp::material[atom.material].fill == false || mp::material[atom.material].non_magnetic == 0)){
         create::num_total_atoms_non_filler++;
      }
   }

   // check if there are unneeded atoms
   if(num_atoms!=num_included){
      // create temporary copy for atoms
      std::vector<cs::catom_t> tmp_catom_array(num_atoms);
      tmp_catom_array=catom_array;
      // resize original array to new number of atoms
      catom_array.resize(num_included);
      int atom=0;
      // loop over all existing atoms (read from the copy: the original array is now shorter)
      for(int a=0;a<num_atoms;a++){
         const cs::catom_t& old_atom = tmp_catom_array[a];
         if(old_atom.include == false) continue;
         const bool removed_non_magnetic = remove_non_magnetic && mp::material[old_atom.material].non_magnetic == 1;
         // if atom is to be included and is not removed copy to new array
         if(!removed_non_magnetic){
            catom_array[atom]=old_atom;
            atom++;
         }
         // if atom is part of a non-magnetic material to be removed then save to nm array
         else{
            cs::nm_atom_t tmp;
            tmp.x = old_atom.x;
            tmp.y = old_atom.y;
            tmp.z = old_atom.z;
            tmp.mat = old_atom.material;
            tmp.cat = old_atom.lh_category;
            tmp.grain = old_atom.grain;
            // save atom to non-magnet array
            cs::non_magnetic_atoms_array.push_back(tmp);
         }
      }
      tmp_catom_array.resize(0);

      if(remove_non_magnetic) zlog << zTs() << "Removed " << cs::non_magnetic_atoms_array.size() << " non-magnetic atoms from system" << std::endl;

   }

   return;

}
}

int intermixing(std::vector<cs::catom_t> & catom_array){
   // check calling of routine if error checking is activated
   if(err::check==true){std::cout << "cs::intermixing has been called" << std::endl;}

   // re-seed random number generator on each CPU with a different number
   create::internal::grnd.seed(vmpi::parallel_rng_seed(create::internal::mixing_seed));
   if(create::internal::decomposition_independent_random) create::internal::check_keyed_random(catom_array);

   // loop over all atoms
   for(unsigned int atom=0;atom<catom_array.size();atom++){
      // get current material
      int current_material=catom_array[atom].material;
      int final_material=current_material;

      //loop over all potential intermixing materials
      for(int mat=0;mat<mp::num_materials;mat++){
         if(mp::material[current_material].intermixing[mat]>0.0){
            // find which region atom is in and test for probability of different material
            double z=catom_array[atom].z;
            double min = create::internal::mp[mat].min*cs::system_dimensions[2];
            double max = create::internal::mp[mat].max*cs::system_dimensions[2];
            double mean = (min+max)/2.0;
            if(z<=min){
               double probability=0.5+0.5*tanh((z-min)/(mp::material[current_material].intermixing[mat]*cs::system_dimensions[2]));
               if(create::internal::draw_uniform(create::internal::mixing_seed, catom_array[atom], mat) < probability) final_material=mat;
            }
            else if(z>min && z<=mean){
               double probability=0.5+0.5*tanh((z-min)/(mp::material[current_material].intermixing[mat]*cs::system_dimensions[2]));
               if(create::internal::draw_uniform(create::internal::mixing_seed, catom_array[atom], mat) < probability) final_material=mat;
            }
            else if(z>mean && z<=max){
               double probability=0.5-0.5*tanh((z-max)/(mp::material[current_material].intermixing[mat]*cs::system_dimensions[2]));
               if(create::internal::draw_uniform(create::internal::mixing_seed, catom_array[atom], mat) < probability) final_material=mat;
            }
            else if(z>max){
               double probability=0.5-0.5*tanh((z-max)/(mp::material[current_material].intermixing[mat]*cs::system_dimensions[2]));
               //std::cout << current_material << "\t" << mat << "\t" << atom << "\t" << z << "\t" << max << "\t" << probability << std::endl;
               if(create::internal::draw_uniform(create::internal::mixing_seed, catom_array[atom], mat) < probability) final_material=mat;
            }
         }
      }

      // set final material
      catom_array[atom].material=final_material;
   }

   return EXIT_SUCCESS;
}

void dilute (std::vector<cs::catom_t> & catom_array){
   // check calling of routine if error checking is activated
   if(err::check==true){std::cout << "cs::dilute has been called" << std::endl;}

   // re-seed random number generator on each CPU with a different number
   create::internal::grnd.seed(vmpi::parallel_rng_seed(create::internal::dilute_seed));
   if(create::internal::decomposition_independent_random) create::internal::check_keyed_random(catom_array);

   // loop over all atoms
   for(unsigned int atom=0;atom<catom_array.size();atom++){
      // if atom material is alloy master
      int local_material=catom_array[atom].material;
      double probability = mp::material[local_material].density;
      if(create::internal::draw_uniform(create::internal::dilute_seed, catom_array[atom], 0) > probability) catom_array[atom].include=false;
   }

   return;
}

//-----------------------------------------------------------
//
///  Function to replace deleted atoms with in-fill material
//
///  Can be used to create embedded nanoparticle arrays or
///  granular recording media.
//
///  v1 18/09/2013
///  (c) R F L Evans
//
//-----------------------------------------------------------
void fill(std::vector<cs::catom_t> & catom_array){
   // check calling of routine if error checking is activated
   if(err::check==true){std::cout << "cs::fill has been called" << std::endl;}

   //loop over all potential fill materials
   for(int mat=0;mat<mp::num_materials;mat++){

      // If material is fill material
      if(mp::material[mat].fill){

         // Calculate min/max heights for fill material (for a partial fill)
         double min = create::internal::mp[mat].min*cs::system_dimensions[2];
         double max = create::internal::mp[mat].max*cs::system_dimensions[2];

         // loop over all atoms selecting only deselected atoms within min/max
         for(unsigned int atom=0;atom<catom_array.size();atom++){
            if( (catom_array[atom].z < max) && (catom_array[atom].z >= min) && (catom_array[atom].include==false)){
               // set atom to fill material
               catom_array[atom].material=mat;
               // re-include atom
               catom_array[atom].include=true;
            }
         }

      }

   }

   return;

}



} // end of namespace create
