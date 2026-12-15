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
#include <array>
#include <cstdint>
#include <map>
#include <tuple>

// module headers
#include "internal.hpp"

namespace{

// dipole fields (T) written by one run of vampire
struct dipole_fields_t{
   std::vector<std::array<double,3>> atom_field; // atomistic fields, sorted by atomic position
   std::vector<std::array<double,3>> cell_field; // cell fields of cells containing atoms, in cell order
   double energy = 0.0;                          // magnetostatic energy (J) at time 0
};

// read the atomistic and (if cells) cell dipole fields written by a run. The atoms are sorted by
// position, as the order of atoms in the output depends on the number of processes. Non-magnetic
// atoms (zero moment) are skipped.
bool read_dipole_fields(dipole_fields_t& fields, const bool cells = true){

   std::ifstream positions("atomistic_dipole_positions.txt");
   std::ifstream atom_fields("atomistic_dipole_field.txt");
   std::ifstream cell_fields("dipole-field.txt");
   std::ifstream output("output");
   if(!positions.is_open() || !atom_fields.is_open() || (cells && !cell_fields.is_open()) || !output.is_open()) return false;

   // atomic positions rounded to 0.001 A as the sort key
   std::map<std::tuple<int64_t,int64_t,int64_t>, std::array<double,3>> sorted;
   double x, y, z, m;
   std::array<double,3> b;
   while(positions >> x >> y >> z >> m && atom_fields >> b[0] >> b[1] >> b[2]){
      if(m == 0.0) continue;
      sorted[std::make_tuple(std::llround(x*1000.0), std::llround(y*1000.0), std::llround(z*1000.0))] = b;
   }
   for(const auto& atom : sorted) fields.atom_field.push_back(atom.second);

   // cell id, number of atoms, position, moment and field
   int id, num_atoms;
   while(cells && cell_fields >> id >> num_atoms >> x >> y >> z >> m >> b[0] >> b[1] >> b[2]){
      if(num_atoms > 0) fields.cell_field.push_back(b);
   }

   // first data line of output: time step, mx, my, mz, |m|, magnetostatic energy
   std::string line;
   while(std::getline(output, line) && (line.empty() || line[0] == '#'));
   std::stringstream data(line);
   int64_t step;
   if(!(data >> step >> x >> y >> z >> m >> fields.energy)) return false;

   return !fields.atom_field.empty() && (!cells || !fields.cell_field.empty());

}

// true if the log file of the last run contains text
bool log_contains(const std::string& text){
   std::ifstream log("log");
   std::string line;
   while(std::getline(log, line)) if(line.find(text) != std::string::npos) return true;
   return false;
}

// relative rms difference sqrt( sum |b - b_ref|^2 / sum |b_ref|^2 ) between two field lists
double relative_rms_difference(const std::vector<std::array<double,3>>& b, const std::vector<std::array<double,3>>& b_ref){
   double sum_d2 = 0.0;
   double sum_ref2 = 0.0;
   for(size_t i = 0; i < b.size(); i++){
      for(int k = 0; k < 3; k++){
         sum_d2 += (b[i][k] - b_ref[i][k])*(b[i][k] - b_ref[i][k]);
         sum_ref2 += b_ref[i][k]*b_ref[i][k];
      }
   }
   return std::sqrt(sum_d2/sum_ref2);
}

// remove files written by a run
void cleanup(){
   vt::remove({"output", "log", "atomistic_dipole_positions.txt", "atomistic_dipole_field.txt", "dipole-field.txt"});
}

}

//------------------------------------------------------------------------------
// Test that the tensor and hierarchical dipole solvers agree with the exact
// atomistic solver for a two atom thick cylinder (sc, a = 2.87 A, mu_s = 2.2 muB,
// 1 nm cells) magnetised along (1,0,1), e.g. dipole/cylinder (10 nm diameter,
// 1898 atoms), dipole/cylinder-fill (the same in a kept non-magnetic fill) or
// dipole/disc (50 nm diameter, 47698 atoms).
//
//    input-atomistic, input-tensor, input-hierarchical
//
// The relative rms differences from the atomistic fields must be below
// atom_tol for the atomistic fields and cell_tol for the cell fields (the
// atomistic solver's cell field is the mean field of the atoms in the cell),
// and the hierarchical cell fields must agree with the tensor cell fields
// within hierarchical_tol. The mean atomistic field must give demagnetising
// factors with Nxx + Nyy + Nzz = 1 within 0.01, where Nxx = 1 - <Bx>/(mu0 Mx).
// The magnetostatic energy must equal (1/2) mu0 Ms^2 V m.N.m with these
// factors, within 1e-6 for the atomistic solver (where it is an identity) and
// within energy_tol for the tensor and hierarchical solvers.
//------------------------------------------------------------------------------
bool dipole_solver_test(const std::string dir, double atom_tol, double cell_tol, double hierarchical_tol, double energy_tol, const std::string executable){

   // get root directory
   std::string path = std::filesystem::current_path();

   // fixed-width output for prettiness
   std::stringstream test_name;
   test_name << "Testing dipole solvers for " << dir;
   std::cout << std::setw(60) << std::left << test_name.str() << " : " << std::flush;

   // change directory
   if( !vt::chdir(path+"/data/"+dir) ) return false;
   cleanup();

   // run each solver and read the fields
   const std::vector<std::string> solvers = {"atomistic", "tensor", "hierarchical"};
   std::vector<dipole_fields_t> fields(solvers.size());
   std::string error;
   for(size_t s = 0; s < solvers.size() && error.empty(); s++){
      if(vt::system(executable + " --input-file input-" + solvers[s]) != 0) error = "error running vampire (" + solvers[s] + ")";
      else if(!read_dipole_fields(fields[s])) error = "missing dipole field output (" + solvers[s] + ")";
      cleanup();
   }

   // return to parent directory
   if( !vt::chdir(path) ) return false;

   if(error.empty()){
      for(size_t s = 1; s < solvers.size(); s++){
         if(fields[s].atom_field.size() != fields[0].atom_field.size() || fields[s].cell_field.size() != fields[0].cell_field.size()){
            error = "different number of atoms or cells (" + solvers[s] + ")";
         }
      }
   }
   if(!error.empty()){
      std::cout << "FAIL | " << error << std::endl;
      return false;
   }

   // demagnetising factors from the mean atomistic field, mu0 Ms = mu0 mu_s / a^3 and m = (1,0,1)/sqrt(2)
   const double mu0_ms = 4.0e-7*M_PI * 2.2*9.2740100783e-24 / (2.87e-10*2.87e-10*2.87e-10);
   const double m = 1.0/std::sqrt(2.0);
   std::array<double,3> mean_b = {0.0, 0.0, 0.0};
   for(const auto& b : fields[0].atom_field) for(int k = 0; k < 3; k++) mean_b[k] += b[k]/double(fields[0].atom_field.size());
   const double nxx = 1.0 - mean_b[0]/(mu0_ms*m);
   const double nzz = 1.0 - mean_b[2]/(mu0_ms*m);
   const double trace = 2.0*nxx + nzz; // Nyy = Nxx by symmetry

   // magnetostatic energy (1/2) mu0 Ms^2 V (Nxx mx^2 + Nzz mz^2), with V = number of atoms * a^3
   const double volume = double(fields[0].atom_field.size()) * 2.87e-10*2.87e-10*2.87e-10;
   const double energy = 0.5 * mu0_ms*mu0_ms/(4.0e-7*M_PI) * volume * (nxx*m*m + nzz*m*m);
   std::vector<double> energy_error(solvers.size());
   for(size_t s = 0; s < solvers.size(); s++) energy_error[s] = std::abs(fields[s].energy/energy - 1.0);

   const double tensor_atom = relative_rms_difference(fields[1].atom_field, fields[0].atom_field);
   const double hierarchical_atom = relative_rms_difference(fields[2].atom_field, fields[0].atom_field);
   const double tensor_cell = relative_rms_difference(fields[1].cell_field, fields[0].cell_field);
   const double hierarchical_cell = relative_rms_difference(fields[2].cell_field, fields[0].cell_field);
   const double hierarchical_tensor = relative_rms_difference(fields[2].cell_field, fields[1].cell_field);

   if(tensor_atom < atom_tol && hierarchical_atom < atom_tol && tensor_cell < cell_tol && hierarchical_cell < cell_tol &&
      hierarchical_tensor < hierarchical_tol && std::abs(trace - 1.0) < 0.01 &&
      energy_error[0] < 1.0e-6 && energy_error[1] < energy_tol && energy_error[2] < energy_tol){
      std::cout << "OK" << std::endl;
      return true;
   }
   else{
      std::cout << "FAIL | rms difference from atomistic: atoms (tensor, hierarchical) " << tensor_atom << ", " << hierarchical_atom
                << "; cells " << tensor_cell << ", " << hierarchical_cell << "; hierarchical-tensor cells " << hierarchical_tensor
                << "; Nxx + Nyy + Nzz = " << trace << "; relative energy error (atomistic, tensor, hierarchical) "
                << energy_error[0] << ", " << energy_error[1] << ", " << energy_error[2] << std::endl;
      return false;
   }

}

//------------------------------------------------------------------------------
// Test that the atomistic FFT dipole solver gives the field of the atomistic
// solver to round-off: an open hcp bilayer (four sites per unit cell, at 1/3
// and 5/6 of the cell) of two materials with different moments and random
// spins, so that every site pair and every tensor component contributes.
//
//    input-atomistic, input-atomistic-fft
//
// The relative rms difference of the fields of the magnetic atoms and the
// relative difference of the magnetostatic energies must be below tol. In a
// build without FFTW the atomistic-fft run must instead stop with the FFTW
// error message.
//------------------------------------------------------------------------------
bool dipole_fft_test(const std::string dir, const std::string reference, const std::string solver, double tol, const std::string executable){

   // get root directory
   std::string path = std::filesystem::current_path();

   // fixed-width output for prettiness
   std::stringstream test_name;
   test_name << "Testing " << solver << " dipole solver for " << dir;
   std::cout << std::setw(60) << std::left << test_name.str() << " : " << std::flush;

   // change directory
   if( !vt::chdir(path+"/data/"+dir) ) return false;
   cleanup();

   dipole_fields_t atomistic, fft; // reference and FFT solver fields
   std::string error;
   bool without_fftw = false;
   if(vt::system(executable + " --input-file input-" + reference) != 0) error = "error running vampire (" + reference + ")";
   else if(!read_dipole_fields(atomistic, false)) error = "missing dipole field output (" + reference + ")";
   cleanup();
   if(error.empty()){
      // (error messages go to the log file, so the terminal output is discarded)
      if(vt::system(executable + " --input-file input-" + solver + " 2>/dev/null") != 0){
         // a build without FFTW must refuse the solver with a message
         if(log_contains("requires a build with FFTW")) without_fftw = true;
         else error = "error running vampire (" + solver + ")";
      }
      else if(!read_dipole_fields(fft, false)) error = "missing dipole field output (" + solver + ")";
   }
   cleanup();

   // return to parent directory
   if( !vt::chdir(path) ) return false;

   if(error.empty() && without_fftw){
      std::cout << "OK (build without FFTW: solver refused)" << std::endl;
      return true;
   }
   if(error.empty() && fft.atom_field.size() != atomistic.atom_field.size()) error = "different number of atoms";
   if(!error.empty()){
      std::cout << "FAIL | " << error << std::endl;
      return false;
   }

   const double field_error = relative_rms_difference(fft.atom_field, atomistic.atom_field);
   const double energy_error = std::abs(fft.energy/atomistic.energy - 1.0);

   if(field_error < tol && energy_error < tol){
      std::cout << "OK" << std::endl;
      return true;
   }
   else{
      std::cout << "FAIL | relative rms field difference from " << reference << " " << field_error
                << "; relative energy difference " << energy_error << std::endl;
      return false;
   }

}

//------------------------------------------------------------------------------
// Test the cell fields of the macrocell fft dipole solver against a reference
// from an independent calculation of the same model, for a system with periodic
// boundaries (dipole/fft-periodic):
//
//    input                      (writes dipole-field.txt)
//    reference-dipole-field.txt (cell id, Bx, By, Bz of the cells with atoms)
//
// The relative rms difference of the cell fields must be below tol. A build
// without FFTW must refuse the solver with a message.
//------------------------------------------------------------------------------
bool dipole_fft_reference_test(const std::string dir, double tol, const std::string executable){

   // get root directory
   std::string path = std::filesystem::current_path();

   // fixed-width output for prettiness
   std::stringstream test_name;
   test_name << "Testing periodic fft dipole solver for " << dir;
   std::cout << std::setw(60) << std::left << test_name.str() << " : " << std::flush;

   // change directory
   if( !vt::chdir(path+"/data/"+dir) ) return false;
   cleanup();

   dipole_fields_t fft;
   std::string error;
   bool without_fftw = false;
   // (error messages go to the log file, so the terminal output is discarded)
   if(vt::system(executable + " 2>/dev/null") != 0){
      if(log_contains("requires a build with FFTW")) without_fftw = true;
      else error = "error running vampire";
   }
   else if(!read_dipole_fields(fft)) error = "missing dipole field output";
   cleanup();

   // reference fields of the cells with atoms, in cell order
   std::vector<std::array<double,3>> reference;
   std::ifstream reference_file("reference-dipole-field.txt");
   std::string line;
   while(std::getline(reference_file, line)){
      if(line.empty() || line[0] == '#') continue;
      std::stringstream data(line);
      int id;
      std::array<double,3> b;
      if(data >> id >> b[0] >> b[1] >> b[2]) reference.push_back(b);
   }

   // return to parent directory
   if( !vt::chdir(path) ) return false;

   if(error.empty() && without_fftw){
      std::cout << "OK (build without FFTW: solver refused)" << std::endl;
      return true;
   }
   if(error.empty() && reference.empty()) error = "missing reference-dipole-field.txt";
   if(error.empty() && fft.cell_field.size() != reference.size()) error = "different number of cells";
   if(!error.empty()){
      std::cout << "FAIL | " << error << std::endl;
      return false;
   }

   const double field_error = relative_rms_difference(fft.cell_field, reference);
   if(field_error < tol){
      std::cout << "OK" << std::endl;
      return true;
   }
   else{
      std::cout << "FAIL | relative rms cell field difference from reference " << field_error << std::endl;
      return false;
   }

}
