//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Andrea Meo and Richard F L Evans 2016. All rights reserved.
//
//------------------------------------------------------------------------------
//

// C standard library headers
#include <string>

// Vampire headers
#include "cells.hpp"
#include "dipole.hpp"
#include "errors.hpp"
#include "vio.hpp"
#include "vmpi.hpp"

// dipole module headers
#include "internal.hpp"

namespace dipole{

   //---------------------------------------------------------------------------
   // Function to process input file parameters for dipole module
   //---------------------------------------------------------------------------
   bool match_input_parameter(std::string const key, std::string const word, std::string const value, std::string const unit, int const line){

      // Check for valid key, if no match return false
      std::string prefix="dipole";
      if(key!=prefix) return false;

      //-------------------------------------------------------------------
      std::string test="solver";
      if(word==test){
         test="macrocell";
         if(value == test){
            dipole::internal::solver = dipole::internal::macrocell;
            // enable dipole calculation
            dipole::activated=true;
            return true;
         }
         test="tensor";
         if(value == test){
            dipole::internal::solver = dipole::internal::tensor;
            // enable dipole calculation
            dipole::activated=true;
            return true;
         }
         test="atomistic";
         if(value == test){
            dipole::internal::solver = dipole::internal::atomistic;
            // enable dipole calculation
            dipole::activated=true;
            return true;
         }
         test="hierarchical";
         if(value == test){
            dipole::internal::solver = dipole::internal::hierarchical;
            // enable dipole calculation
            dipole::activated=true;
            return true;
         }
         test="fft";
         if(value == test){
            #ifndef FFT
               err::fatal("Error - dipole:solver = fft requires a build with FFTW 3 (add -DFFT and -lfftw3 with the FFTW and LIBS variables in the makefile)");
            #endif
            dipole::internal::solver = dipole::internal::fft;
            // enable dipole calculation
            dipole::activated=true;
            return true;
         }

         test="atomistic-fft";
         if(value == test){
            #ifndef FFT
               err::fatal("Error - dipole:solver = atomistic-fft requires a build with FFTW 3 (add -DFFT and -lfftw3 with the FFTW and LIBS variables in the makefile)");
            #endif
            dipole::internal::solver = dipole::internal::atomisticfft;
            // enable dipole calculation
            dipole::activated=true;
            return true;
         }
         else{
            terminaltextcolor(RED);
            std::cerr << "Error: Value for \'" << prefix << ":" << word << "\' must be one of:" << std::endl;
            std::cerr << "\t\"macrocell\"" << std::endl;
            std::cerr << "\t\"tensor\"" << std::endl;
            std::cerr << "\t\"atomistic\"" << std::endl;
            std::cerr << "\t\"hierarchical\"" << std::endl;
            std::cerr << "\t\"fft\"" << std::endl;
            std::cerr << "\t\"atomistic-fft\"" << std::endl;
            terminaltextcolor(WHITE);
            err::vexit();
         }
      }
      //-------------------------------------------------------------------
      test="field-update-rate";
      if(word==test){
         int dpur=atoi(value.c_str());
         vin::check_for_valid_int(dpur, word, line, prefix, 0, 1000000,"input","0 - 1,000,000");
         dipole::update_rate=dpur;
         dipole::internal::update_rate_set = true;
         return true;
      }
      //-------------------------------------------------------------------
      test="cutoff-radius";
      if(word==test){
         double dpur=atof(value.c_str());
         vin::check_for_valid_value(dpur, word, line, prefix, unit, "",  1.0, 1.0e6,"input","1.0 - 1,000,000.0");
         dipole::cutoff=dpur;
         return true;
      }
      test="on-the-fly-tensors";
      if(word==test){
         // tensor solver: compute each cell's tensors when the field is updated instead of storing them all
         dipole::internal::on_the_fly_tensors = vin::check_for_valid_bool(value, word, line, prefix, "input");
         return true;
      }
      //-------------------------------------------------------------------
      test="non-magnetic-sensors";
      if(word==test){
         // calculate the field at kept non-magnetic atoms (which never contribute to it); the macro-cell solvers
         // need the cells without magnetic atoms kept as field points (cells:probe-non-magnetic-cells)
         dipole::internal::non_magnetic_sensors = vin::check_for_valid_bool(value, word, line, prefix, "input");
         if(dipole::internal::non_magnetic_sensors) cells::probe_non_magnetic_cells = true;
         return true;
      }
      //-------------------------------------------------------------------
      test="atomistic-tensor-enabled";
      if(word==test){
         dipole::atomsitic_tensor_enabled=true;
      }
      //-------------------------------------------------------------------
      test="output-atomistic-dipole-field";
      if(word==test){
         // set flag to output atomistic dipole field
         dipole::internal::output_atomistic_dipole_field = true;
         return true;
      }
      //-------------------------------------------------------------------
      test="output-dipole-field";
      if(word==test){
         // set flag to output atomistic dipole field
         dipole::internal::output_dipole_field = true;
         return true;
      }
      //-------------------------------------------------------------------
      test="output-timings";
      if(word==test){
         // set flags to output build and update times and memory use checkpoints
         dipole::internal::output_timings = true;
         vmpi::output_memory_checkpoints = true;
         return true;
      }
      //--------------------------------------------------------------------
      // Keyword not found
      //--------------------------------------------------------------------
      return false;

   }

   //---------------------------------------------------------------------------
   // Function to process material parameters
   //---------------------------------------------------------------------------
   bool match_material_parameter(std::string const word, std::string const value, std::string const unit, int const line, int const super_index, const int sub_index){

      // add prefix string
      std::string prefix="material:";

      //--------------------------------------------------------------------
      // Keyword not found
      //--------------------------------------------------------------------
      return false;

   }

   //---------------------------------------------------------------------------
   // Whether the dipole solver reads the per-cell atom lists of the cells module (cells::index_atoms_array and
   // cells::atom_in_cell_coords_array_*). The hierarchical solver builds its own table of atoms per shared memory
   // region instead (hierarchical/region_atoms.cpp).
   //---------------------------------------------------------------------------
   bool uses_cell_atom_lists(){
      return dipole::internal::solver != dipole::internal::hierarchical;
   }

   //---------------------------------------------------------------------------
   // Whether the full size cell arrays of the cells module (an array over every cell on every process) are needed.
   // The hierarchical solver reads only the shared cell arrays, so they are needed with it only if another module
   // reads every cell (dipole::full_cell_fields), the cell dipole fields are written, or cells without magnetic atoms are
   // probed (cells:probe-non-magnetic-cells sets the probe cells up in the full size arrays).
   //---------------------------------------------------------------------------
   bool needs_full_cell_arrays(){
      return !dipole::activated || dipole::internal::solver != dipole::internal::hierarchical ||
             dipole::full_cell_fields || dipole::internal::output_dipole_field || cells::probe_non_magnetic_cells;
   }

} // end of dipole namespace
