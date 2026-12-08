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
// Integration tests for simulation programs, checked against analytic results.
//

// C++ standard library headers
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

// test headers
#include "internal.hpp"

//------------------------------------------------------------------------------
// Domain wall program: a wall relaxed at T = 0 in a uniaxial chain must have the
// tanh profile mz = -tanh((x - x0)/delta). The width delta is fitted from the
// wall profile file dw_file (columns: cell, material, mx, my, mz, atoms) with
// cell size dx: atanh(-mz) is linear in x with slope 1/delta, using cells with
// |mz| < 0.9. The spin at the wall centre must be along centre_x (+1 or -1 for
// the sign of mx, i.e. a Neel wall along x).
//------------------------------------------------------------------------------
bool domain_wall_test(const std::string dir, const std::string dw_file, double dx, double expected_delta, double tol,
                      double centre_x, const std::string executable){

   // record where we started so we can return after the test
   std::string path = std::filesystem::current_path();

   std::stringstream test_name;
   test_name << "Testing wall width for " << dir;
   std::cout << std::setw(60) << std::left << test_name.str() << " : " << std::flush;

   // enter the test data directory
   if( !vt::chdir(path+"/data/"+dir) ) return false;

   // run vampire; non-zero exit code means something went wrong
   int vmp = vt::system(executable);

   // read the final wall profile
   std::vector<double> x, mx, mz;
   std::ifstream ifile(dw_file);
   std::string line;
   while(getline(ifile, line)){
      std::stringstream ss(line);
      double cell, mat, sx, sy, sz, n;
      if(ss >> cell >> mat >> sx >> sy >> sz >> n){
         x.push_back(cell*dx);
         mx.push_back(sx);
         mz.push_back(sz);
      }
   }
   ifile.close();

   // clean up simulation output before returning (keeps the repo clean)
   vt::system("rm -f output log dw-*.txt");
   if( !vt::chdir(path) ) return false;

   if( vmp != 0 || x.size() == 0 ){
      std::cout << "FAIL | vampire did not run or no wall profile in " << dw_file << std::endl;
      return false;
   }

   // least squares fit of atanh(-mz) = (x - x0)/delta for cells in the wall
   double n = 0.0, sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
   double centre_mx = 0.0, min_mz = 2.0;
   for(size_t i = 0; i < x.size(); i++){
      if(std::abs(mz[i]) < 0.9){
         const double y = std::atanh(-mz[i]);
         n += 1.0;
         sx += x[i];
         sy += y;
         sxx += x[i]*x[i];
         sxy += x[i]*y;
      }
      if(std::abs(mz[i]) < min_mz){
         min_mz = std::abs(mz[i]);
         centre_mx = mx[i];
      }
   }
   if(n < 3.0){
      std::cout << "FAIL | fewer than 3 cells in the wall" << std::endl;
      return false;
   }
   const double slope = (n*sxy - sx*sy)/(n*sxx - sx*sx);
   const double delta = 1.0/slope;

   const bool width_ok = std::abs(delta - expected_delta) <= tol*expected_delta;
   const bool centre_ok = centre_x*centre_mx > 0.99;
   if(width_ok && centre_ok){
      std::cout << "OK" << std::endl;
      return true;
   }
   std::cout << "FAIL | width expected " << expected_delta << " A, obtained " << delta << " A; centre mx " << centre_mx << std::endl;
   return false;

}
