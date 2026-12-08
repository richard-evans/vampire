//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2026. All rights reserved.
//
//------------------------------------------------------------------------------

// C++ standard library headers
#include <cstdint>
#include <iostream>

// Vampire headers
#include "montecarlo.hpp"
#include "vio.hpp"

// montecarlo module headers
#include "internal.hpp"

namespace montecarlo{

   namespace{
      // marks the Monte Carlo section of a checkpoint file (older files do not have it)
      const uint64_t checkpoint_magic = 0x3153434d43504d56ULL;
   }

   //---------------------------------------------------------------------------
   // Function to write the adaptive state of the Monte Carlo moves to a
   // checkpoint file: the trial width of the adaptive move is tuned every step
   // (on each process separately), so a continued simulation needs it to
   // repeat an uninterrupted one
   //---------------------------------------------------------------------------
   void save_checkpoint(std::ostream& chkfile){
      chkfile.write(reinterpret_cast<const char*>(&checkpoint_magic), sizeof(uint64_t));
      chkfile.write(reinterpret_cast<const char*>(&internal::adaptive_sigma), sizeof(double));
   }

   //---------------------------------------------------------------------------
   // Function to read the adaptive state of the Monte Carlo moves from a
   // checkpoint file. Older files do not have it: the file is then left at the
   // position where the section would start, and the trial width keeps its
   // starting value
   //---------------------------------------------------------------------------
   void load_checkpoint(std::istream& chkfile, const bool continue_simulation){

      // file already ended (older file)
      const std::streampos position = chkfile.tellg();
      if(!chkfile || position < 0) return;

      uint64_t magic = 0;
      double sigma = 0.0;
      chkfile.read(reinterpret_cast<char*>(&magic), sizeof(uint64_t));
      if(chkfile && magic == checkpoint_magic){
         chkfile.read(reinterpret_cast<char*>(&sigma), sizeof(double));
         if(chkfile && continue_simulation){
            internal::adaptive_sigma = sigma;
            zlog << zTs() << "Monte Carlo adaptive trial width loaded from checkpoint: " << sigma << std::endl;
         }
      }
      else{
         chkfile.clear();
         chkfile.seekg(position);
         if(continue_simulation) zlog << zTs() << "Checkpoint file holds no Monte Carlo state (older file): the adaptive trial width starts again from " << internal::adaptive_sigma << std::endl;
      }

   }

} // end of montecarlo namespace
