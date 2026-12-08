//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Richard F L Evans 2018. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//

// C++ standard library headers
#include <cctype>
#include <cstdlib>
#include <sstream>

// Vampire headers
#include "errors.hpp"
#include "vio.hpp"

// vio module headers
#include "internal.hpp"

// vin namespace
namespace vin{

//------------------------------------------------------------
// Simple function to convert string to unit64_t
//------------------------------------------------------------
uint64_t str_to_uint64(std::string input_str){

   // intermediate double variable
   double value_dbl = 0.0;

   // load value into std::sstream for safe type conversion
   std::stringstream value_ss(input_str);

   // read value into double
   value_ss >> value_dbl;

   // truncate negative numbers to zero
   if(value_dbl < 0.0){
      value_dbl = 0.0;
   }

   // cast double to uint64_t
   uint64_t value = uint64_t(value_dbl);

   // return unit64_t
   return value;

}

//------------------------------------------------------------------------------
// Function to convert string to uint32_t, stopping the program for values
// outside 0 - 4,294,967,295 (including negative values) rather than wrapping
//------------------------------------------------------------------------------
uint32_t str_to_uint32(std::string input_str, std::string word, int line, std::string prefix, std::string input_file_type){

   // intermediate double variable (holds every uint32_t value exactly)
   double value_dbl = 0.0;

   // load value into std::sstream for safe type conversion
   std::stringstream value_ss(input_str);

   // read value into double
   value_ss >> value_dbl;

   // check for valid range
   if( (value_dbl < 0.0) || (value_dbl > 4294967295.0) ){
      std::ostringstream message;
      message << "Error: " << parameter_name(prefix, word) << " on line " << line << " of " << input_file_type << " file must be in the range 0 - 4,294,967,295.";
      err::fatal(message.str());
   }

   // cast double to uint32_t
   uint32_t value = uint32_t(value_dbl);

   // return uint32_t
   return value;

}

//------------------------------------------------------------
// Simple function to convert string to int
//------------------------------------------------------------
int str_to_int(std::string input_str){

   // intermediate double variable
   double value = 0.0;

   // load value into std::sstream for safe type conversion
   std::stringstream value_ss(input_str);

   // read value into double
   value_ss >> value;

   // return int as cast
   return int(value);

}

//------------------------------------------------------------------------------
// Simple function to convert string to double
//------------------------------------------------------------------------------
double str_to_double(std::string input_str){

   // intermediate double variable
   double value = 0.0;

   // load value into std::sstream for safe type conversion
   std::stringstream value_ss(input_str);

   // read value into double
   value_ss >> value;

   // return double value
   return value;

}

//------------------------------------------------------------------------------
// Function to convert string to double, stopping the program if the string is
// not a number (atof and str_to_double above return 0 for text)
//------------------------------------------------------------------------------
double str_to_double(std::string input_str, std::string word, int line, std::string prefix, std::string input_file_type){

   // read the number and check that nothing but white space follows it
   const char* start = input_str.c_str();
   char* end = nullptr;
   const double value = std::strtod(start, &end);
   bool valid = (end != start);
   for(const char* c = end; valid && *c != '\0'; c++){
      if(!std::isspace(static_cast<unsigned char>(*c))) valid = false;
   }

   if(!valid){
      std::ostringstream message;
      message << "Error: " << parameter_name(prefix, word) << " on line " << line << " of " << input_file_type << " file must be a number, not \"" << input_str << "\".";
      err::fatal(message.str());
   }

   return value;

}

} // end of namespace vin
