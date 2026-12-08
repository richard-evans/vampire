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
#include <iomanip>

// module headers
#include "internal.hpp"

//------------------------------------------------------------------------------
// Test of vampire --version: it must print a version number and the git commit
// of the build, a 40 character hash (with -dirty for a modified working tree)
// or unknown for a build from a copy without git. The executable command must
// not redirect stdout.
//------------------------------------------------------------------------------
bool version_test(const std::string executable){

   std::cout << std::setw(60) << std::left << "Testing --version (version and git commit)" << " : " << std::flush;

   const std::string file = (std::filesystem::temp_directory_path() / "vampire-version-test.txt").string();
   if(vt::system(executable + " --version > " + file) != 0){
      std::cout << "FAIL | error running vampire --version" << std::endl;
      return false;
   }

   std::string version;
   std::string hash;
   std::ifstream ifile(file);
   std::string line;
   while(getline(ifile, line)){
      std::stringstream liness(line);
      std::string word;
      liness >> word;
      if(word == "vampire") liness >> word >> version; // vampire version <version>
      if(word == "Githash") liness >> hash;
   }
   ifile.close();
   vt::remove({file});

   // a hash is 40 hexadecimal digits, optionally followed by -dirty
   bool hash_ok = (hash == "unknown");
   if(hash.size() == 40 || (hash.size() == 46 && hash.substr(40) == "-dirty")){
      hash_ok = true;
      for(int i = 0; i < 40; i++){
         if(std::string("0123456789abcdef").find(hash[i]) == std::string::npos) hash_ok = false;
      }
   }

   if(version.empty() || !hash_ok){
      std::cout << "FAIL | version: '" << version << "' githash: '" << hash << "'" << std::endl;
      return false;
   }

   std::cout << "OK" << std::endl;
   return true;

}
