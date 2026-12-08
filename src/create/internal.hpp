#ifndef CREATE_INTERNAL_H_
#define CREATE_INTERNAL_H_
//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2016. All rights reserved.
//
//------------------------------------------------------------------------------

//---------------------------------------------------------------------
// Defines shared internal data structures and functions for the
// create implementation. These functions should
// not be accessed outside of the create module.
//---------------------------------------------------------------------

// transitional arrangement - need old create header for catom_t
// Should eventually move class definition to this file
#include "create.hpp"

// Vampire headers
#include "material.hpp"
#include "mtrand.hpp"

namespace create{
   namespace internal{

      //-----------------------------------------------------------------------------
      // Internal data type definitions
      //-----------------------------------------------------------------------------

      // alloy datatypes
      enum host_alloy_d_t { homogeneous, random, granular };
      enum slave_alloy_d_t { native, reciprocal, uniform };

      struct core_radius_t{
         int mat;
         double radius;
      };

      // simple struct storing 2d points
      struct points_t{

         double x;
         double y;

         // simple constructor fpr struct
         points_t(double xi = 0.0, double yi = 0.0){
            x = xi;
            y = yi;
         }

      };

      // simple class for slave material properties
      class slave_material_t{

      public:
         double fraction;
         double variance;
         slave_alloy_d_t slave_alloy_distribution;
         // constructor
         slave_material_t ():
            fraction(0.0),
            variance(0.1),
            slave_alloy_distribution(native)
            {};
      };

      //-----------------------------------------------------------------------------
      // materials class for storing create material parameters
      //-----------------------------------------------------------------------------
      class mp_t{

      private:

      public:
         // variables
         bool alloy_master; // flag specifying if material is host material
         double host_alloy_smoothness;
         double host_alloy_scale;
         bool save_host_alloy_profile;
         std::string save_file_name;
         host_alloy_d_t host_alloy_distribution; // enum specifying type of alloy distribution
         std::vector<slave_material_t> slave_material; // array of slave alloys for host
         bool sub_fill; // flag to determine if material fills voided space in substructure
         double voronoi_grain_substructure_nucleation_height; // value determines start point of nucleated grains
         int unit_cell_category; // association of material to unit cell id
         bool unit_cell_category_set = false; // unit cell category given explicitly (material:unit-cell-category)
         double min; // minimum material height
         double max; // maximum material height

         bool geometry = false; // define geometry for material
         std::vector<points_t> geometry_points; // array of geometry coordinates

         // constructor
         mp_t ():
            alloy_master(false),
            host_alloy_smoothness(2.0),
            host_alloy_scale (50.0),
            save_host_alloy_profile(false),
            save_file_name(""),
            host_alloy_distribution(internal::homogeneous),
            sub_fill(false),
            voronoi_grain_substructure_nucleation_height(0.0),
            unit_cell_category(0),
            min(0.0),
            max(1.0)
            {
               // resize array of slave materials
               slave_material.resize(mp::max_materials);
            };
      };

      //-----------------------------------------------------------------------------
      // Internal shared variables used for creation
      //-----------------------------------------------------------------------------
      extern std::vector<create::internal::mp_t> mp; // array of material properties
      extern MTRand grnd; // general random number generator for create functions

      extern int alloy_seed;  // random seed to control alloying of atoms
      // create:grain-random-seed - seeds per-atom material selection during
      // granular ALLOYING (see alloy.cpp). Despite the name, this does NOT
      // seed the grain tessellation itself; that is grains::internal::grain_structure_seed
      // (create:grain-structure-random-seed), owned by the grains module.
      extern int grain_seed;
      extern int dilute_seed; // random seed to control dilution of atoms
      extern int mixing_seed; // random seed to control intermixing of atoms
      extern int spin_init_seed; // random seed to control ranomised spin directions
      // draw the random choices of alloying, intermixing and dilution from the key of each atom
      // instead of a random number sequence per process (create:decomposition-independent-random)
      extern bool decomposition_independent_random;

      extern double faceted_particle_100_radius; // 100 facet radius
      extern double faceted_particle_110_radius; // 110 facet radius
      extern double faceted_particle_111_radius; // 111 facet radius
      extern double cone_angle; // angle of cone to truncate cylinder

      extern double bubble_radius;
      extern double bubble_nucleation_height;

      extern bool select_material_by_geometry;  // Toggle override of input material type by geometry
      extern bool select_material_by_z_height;
      extern bool auto_unit_cell_categories; // create:unit-cell-categories = auto: material n takes unit cell material n

      // function to apply create:unit-cell-categories and log the unit cell materials generated
      void set_unit_cell_categories(const uc::unit_cell_t& unit_cell);

      //-----------------------------------------------------------------------------
      // Internal functions for create module
      //-----------------------------------------------------------------------------
      void set_atom_vars(std::vector<cs::catom_t> &, neighbours::list_t& bilinear, neighbours::list_t& biquadratic);

      extern void alloy(std::vector<cs::catom_t> & catom_array);
      extern void layers(std::vector<cs::catom_t> & catom_array);
      extern void roughness(std::vector<cs::catom_t> & catom_array);
      extern void bubble(std::vector<double>& particle_origin, std::vector<cs::catom_t> & catom_array, const int grain);
      extern void bulk(std::vector<cs::catom_t> & catom_array);
      extern void cone(std::vector<double>& particle_origin, std::vector<cs::catom_t> & catom_array, const int grain);
      extern void cube(std::vector<double>& particle_origin, std::vector<cs::catom_t> & catom_array, const int grain);
      extern void cylinder(std::vector<double>& particle_origin, std::vector<cs::catom_t> & catom_array, const int grain);
      extern void ellipse(std::vector<double>& particle_origin,std::vector<cs::catom_t> & catom_array, const int grain);
      extern void ellipsoid(std::vector<double>& particle_origin, std::vector<cs::catom_t> & catom_array, const int grain);
      extern void faceted(std::vector<double>& particle_origin, std::vector<cs::catom_t> & catom_array, const int grain);
      extern void geometry(std::vector<cs::catom_t>& catom_array);
      extern void sphere(std::vector<double>& particle_origin, std::vector<cs::catom_t> & catom_array, const int grain);
      extern void sphere_size(std::vector<double>& particle_origin, std::vector<cs::catom_t> & catom_array, const int grain, const double agg_particle_scale);
      extern void teardrop(std::vector<double>& particle_origin, std::vector<cs::catom_t> & catom_array, const int grain);
      extern void truncated_octahedron(std::vector<double>& particle_origin, std::vector<cs::catom_t> & catom_array, const int grain);

      extern void agglomorate(std::vector<cs::catom_t> & catom_array);
      extern void particle(std::vector<cs::catom_t> &);
      extern void particle_array(std::vector<cs::catom_t> &);
      extern void hex_particle_array(std::vector<cs::catom_t> &);
      extern void centre_particle_on_atom(std::vector<double>& particle_origin, std::vector<cs::catom_t>& catom_array);
      extern void sort_atoms_by_grain(std::vector<cs::catom_t> & catom_array);
      extern void clear_atoms(std::vector<cs::catom_t> &, const bool remove_non_magnetic);

      extern bool compare_radius(core_radius_t first,core_radius_t second);
      extern void calculate_atomic_composition(std::vector<cs::catom_t> & catom_array);

      // MPI functions
      extern void copy_halo_atoms(std::vector<cs::catom_t> & catom_array);
      extern void identify_mpi_boundary_atoms(std::vector<cs::catom_t> & catom_array, neighbours::list_t & cneighbourlist);
      extern void mark_non_interacting_halo(std::vector<cs::catom_t>& catom_array);
      extern void sort_atoms_by_mpi_type(std::vector<cs::catom_t> & catom_array, neighbours::list_t& bilinear, neighbours::list_t& biquadratic);
      extern void init_mpi_comms(std::vector<cs::catom_t> & catom_array);

      // Keys and random numbers independent of the decomposition (atom_keys.cpp)
      uint64_t atom_key(const cs::catom_t& atom);
      bool key_limits_ok(const std::vector<cs::catom_t>& catom_array);
      double keyed_uniform(const uint64_t seed, const uint64_t key, const uint64_t draw);
      void check_keyed_random(const std::vector<cs::catom_t>& catom_array);
      double draw_uniform(const int seed, const cs::catom_t& atom, const uint64_t draw);

   } // end of internal namespace
} // end of create namespace

#endif //CREATE_INTERNAL_H_
