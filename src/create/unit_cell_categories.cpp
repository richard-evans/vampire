//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2026. All rights reserved.
//
//------------------------------------------------------------------------------
//
//   Assignment of materials to the materials (categories) of the unit cell
//
//   Each atom of the unit cell has a unit cell material: the material column of
//   a unit cell file, or the sublattice label of a built-in crystal. A material
//   claims the atoms of one unit cell material (material:unit-cell-category,
//   default the first), and only unit cell materials claimed by some material
//   are generated.
//
//   With create:unit-cell-categories = auto, material n claims unit cell
//   material n, except materials given a category explicitly, and alloy guests
//   and fill materials, which are not sites of the unit cell and keep the
//   default (so they do not cause other unit cell materials to be generated).
//   Materials chosen by region (height, geometry, core-shell) share unit cell
//   materials between layers, so auto cannot number them and is refused.
//
//------------------------------------------------------------------------------

// C++ standard library headers
#include <sstream>
#include <vector>

// Vampire headers
#include "create.hpp"
#include "errors.hpp"
#include "material.hpp"
#include "unitcell.hpp"
#include "vio.hpp"

// create module headers
#include "internal.hpp"

namespace create{

namespace internal{

//------------------------------------------------------------------------------
// Function to apply create:unit-cell-categories and log which unit cell
// materials are generated
//------------------------------------------------------------------------------
void set_unit_cell_categories(const uc::unit_cell_t& unit_cell){

   const int num_materials = mp::num_materials;

   // unit cell materials present in the unit cell
   int num_uc_materials = 0;
   for(size_t a = 0; a < unit_cell.atom.size(); a++){
      if(int(unit_cell.atom[a].mat) + 1 > num_uc_materials) num_uc_materials = unit_cell.atom[a].mat + 1;
   }
   std::vector<int> atoms_of_uc_material(num_uc_materials, 0);
   for(size_t a = 0; a < unit_cell.atom.size(); a++) atoms_of_uc_material[unit_cell.atom[a].mat]++;

   if(auto_unit_cell_categories){

      // materials are chosen by region: the same unit cell material is shared by one material per layer
      // (core-shell particles are set by material:core-shell-size; the default size of 1 is a plain particle)
      if(select_material_by_z_height || select_material_by_geometry || cs::core_shell_particles){
         std::ostringstream message;
         message << "Error: create:unit-cell-categories = auto cannot be used when materials are chosen by region ("
                 << "material:minimum-height or maximum-height, multilayers, interfacial roughness, select-material-by-geometry or core-shell particles), "
                 << "as several materials then share one unit cell material. Set material:unit-cell-category for each material instead.";
         err::fatal(message.str());
      }

      // alloy guests and fill materials are not sites of the unit cell
      std::vector<bool> not_a_site(num_materials, false);
      for(int mat = 0; mat < num_materials; mat++){
         if(mp::material[mat].fill) not_a_site[mat] = true;
         for(int host = 0; host < num_materials; host++){
            if(mp[host].slave_material[mat].fraction > 0.0) not_a_site[mat] = true;
         }
      }

      zlog << zTs() << "Unit cell categories (create:unit-cell-categories = auto):" << std::endl;
      for(int mat = 0; mat < num_materials; mat++){
         if(mp[mat].unit_cell_category_set){
            zlog << zTs() << "   material " << mat+1 << ": unit cell material " << mp[mat].unit_cell_category+1 << " (set explicitly)" << std::endl;
         }
         else if(not_a_site[mat]){
            zlog << zTs() << "   material " << mat+1 << ": unit cell material " << mp[mat].unit_cell_category+1 << " (alloy guest or fill material, default kept)" << std::endl;
         }
         else{
            mp[mat].unit_cell_category = mat;
            zlog << zTs() << "   material " << mat+1 << ": unit cell material " << mat+1 << std::endl;
         }
      }

   }

   // log the unit cell materials that are and are not generated
   std::vector<bool> claimed(num_uc_materials, false);
   for(int mat = 0; mat < num_materials; mat++){
      const int category = mp[mat].unit_cell_category;
      if(category < num_uc_materials) claimed[category] = true;
   }
   for(int uc_mat = 0; uc_mat < num_uc_materials; uc_mat++){
      if(atoms_of_uc_material[uc_mat] == 0) continue;
      zlog << zTs() << "Unit cell material " << uc_mat+1 << " (" << atoms_of_uc_material[uc_mat] << " atoms per unit cell): "
           << (claimed[uc_mat] ? "generated" : "not generated, claimed by no material (material:unit-cell-category)") << std::endl;
   }

   return;

}

} // end of internal namespace

} // end of create namespace
