//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) R F L Evans 2026. All rights reserved.
//
//------------------------------------------------------------------------------
//
//   Domains for the Monte Carlo site order montecarlo:site-order = domains
//
//   The system is divided into cuboid domains, coloured 2 x 2 x 2 (8 colours
//   from the parity of the domain index in x, y and z), as the octants of the
//   parallel Monte Carlo. A Monte Carlo step makes moves domain by domain,
//   colour by colour, so the spins and neighbour data of one domain stay in
//   cache.
//
//   Domains of the same colour are separated by a domain of another colour.
//   They are independent (no atom of one interacts with an atom of another)
//   if every domain is at least as wide as the longest interaction r_max.
//   The serial code does not need this (any order of Metropolis moves is
//   valid), but it is enforced so that domains of one colour can later be
//   updated in parallel, and checked against the actual interaction lists.
//
//------------------------------------------------------------------------------

// C++ standard library headers
#include <algorithm>
#include <cmath>
#include <sstream>
#include <vector>

// Vampire headers
#include "atoms.hpp"
#include "create.hpp"
#include "errors.hpp"
#include "exchange.hpp"
#include "montecarlo.hpp"
#include "vio.hpp"

// montecarlo module headers
#include "internal.hpp"

namespace montecarlo{
namespace internal{

//------------------------------------------------------------------------------
// Number of domains along one dimension of length "length" for a minimum domain
// size "min_size". A periodic dimension needs an even number of domains, or the
// domains either side of the boundary would have the same colour; if it is too
// thin for two domains it gets one domain, which wraps onto itself.
//------------------------------------------------------------------------------
int number_of_domains(const double length, const double min_size, const bool periodic){

   int n = int(length / min_size); // widest domains no smaller than min_size
   if(periodic && n % 2 == 1) n = n - 1;
   if(n < 2) n = 1;

   return n;

}

//------------------------------------------------------------------------------
// Longest interaction r_max: the largest distance from one of the first
// num_atoms atoms to any atom in its exchange energy (shortest distance across
// periodic boundaries)
//------------------------------------------------------------------------------
double longest_interaction(const int num_atoms){

   const std::vector<double>& x = atoms::x_coord_array;
   const std::vector<double>& y = atoms::y_coord_array;
   const std::vector<double>& z = atoms::z_coord_array;

   double r_max = 0.0;
   std::vector<int> interacting_atoms;
   for(int atom = 0; atom < num_atoms; atom++){
      exchange::get_interacting_atoms(atom, interacting_atoms);
      for(unsigned int n = 0; n < interacting_atoms.size(); n++){
         const int j = interacting_atoms[n];
         double d[3] = { x[j] - x[atom], y[j] - y[atom], z[j] - z[atom] };
         for(int k = 0; k < 3; k++){
            if(cs::pbc[k]) d[k] = d[k] - cs::system_dimensions[k] * std::round(d[k] / cs::system_dimensions[k]);
         }
         r_max = std::max(r_max, std::sqrt(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]));
      }
   }

   return r_max;

}

//------------------------------------------------------------------------------
// Reorders atom_list into cubic spatial blocks of side block_size, block by
// block (blocks in x, then y, then z order), and lists where each block starts:
// block b holds atom_list[block_start[b]] ... atom_list[block_start[b+1]-1].
// Used inside the octants of the parallel Monte Carlo, where blocks need not be
// independent (one rank makes the moves of an octant one after another).
//------------------------------------------------------------------------------
void sort_into_blocks(std::vector<int>& atom_list, std::vector<int>& block_start, const double block_size){

   // block index of each atom, as a single number ordered x fastest, then y, then z
   std::vector< std::pair<long long, int> > block_of_atom(atom_list.size());
   for(unsigned int n = 0; n < atom_list.size(); n++){
      const int atom = atom_list[n];
      const long long ix = (long long)std::floor(atoms::x_coord_array[atom] / block_size);
      const long long iy = (long long)std::floor(atoms::y_coord_array[atom] / block_size);
      const long long iz = (long long)std::floor(atoms::z_coord_array[atom] / block_size);
      const long long nb = 1000000; // more blocks than any system has along one direction
      block_of_atom[n] = std::make_pair(ix + nb * (iy + nb * iz), atom);
   }

   // sort by block (keeping atom order within each block) and find where each block starts
   std::stable_sort(block_of_atom.begin(), block_of_atom.end());
   block_start.clear();
   block_start.push_back(0);
   for(unsigned int n = 0; n < block_of_atom.size(); n++){
      atom_list[n] = block_of_atom[n].second;
      if(n + 1 == block_of_atom.size() || block_of_atom[n+1].first != block_of_atom[n].first) block_start.push_back(n + 1);
   }

   return;

}

//------------------------------------------------------------------------------
// Divide the atoms into domains for the domain site order
//------------------------------------------------------------------------------
void initialize_domains(const int num_atoms){

   const std::vector<double>& x = atoms::x_coord_array;
   const std::vector<double>& y = atoms::y_coord_array;
   const std::vector<double>& z = atoms::z_coord_array;

   //---------------------------------------------------------------------------
   // Extent of the system: the periodic length for periodic dimensions, the
   // range of atom coordinates otherwise
   //---------------------------------------------------------------------------
   double origin[3] = { 1.0e300,  1.0e300,  1.0e300};
   double top[3]    = {-1.0e300, -1.0e300, -1.0e300};
   for(int atom = 0; atom < num_atoms; atom++){
      const double r[3] = { x[atom], y[atom], z[atom] };
      for(int k = 0; k < 3; k++){
         origin[k] = std::min(origin[k], r[k]);
         top[k]    = std::max(top[k], r[k]);
      }
   }
   double length[3];
   for(int k = 0; k < 3; k++){
      if(cs::pbc[k]) length[k] = cs::system_dimensions[k];
      else           length[k] = top[k] - origin[k];
   }

   //---------------------------------------------------------------------------
   // Longest interaction r_max
   //---------------------------------------------------------------------------
   const double r_max = longest_interaction(num_atoms);
   std::vector<int> interacting_atoms;

   //---------------------------------------------------------------------------
   // Domain size: at least r_max (automatic: r_max)
   //---------------------------------------------------------------------------
   double min_size = r_max;
   if(domain_size > 0.0){
      if(domain_size < r_max){
         std::ostringstream message;
         message << "montecarlo:domain-size = " << domain_size << " A is smaller than the longest interaction ("
                 << r_max << " A): using " << r_max << " A so that domains of the same colour do not interact";
         err::warning(message.str());
      }
      else min_size = domain_size;
   }
   // guard against a system with no interactions
   if(min_size <= 0.0) min_size = 1.0;

   int num_domains[3];
   double width[3];
   for(int k = 0; k < 3; k++){
      num_domains[k] = number_of_domains(length[k], min_size, cs::pbc[k]);
      width[k] = length[k] / double(num_domains[k]);
   }

   //---------------------------------------------------------------------------
   // Assign atoms to domains
   //---------------------------------------------------------------------------
   const int total_domains = num_domains[0] * num_domains[1] * num_domains[2];
   std::vector<int> atom_domain(num_atoms);
   std::vector<int> domain_colour(total_domains);
   std::vector< std::vector<int> > atoms_in_domain(total_domains);

   for(int iz = 0; iz < num_domains[2]; iz++){
      for(int iy = 0; iy < num_domains[1]; iy++){
         for(int ix = 0; ix < num_domains[0]; ix++){
            const int domain = ix + num_domains[0] * (iy + num_domains[1] * iz);
            domain_colour[domain] = (ix % 2) + 2 * (iy % 2) + 4 * (iz % 2);
         }
      }
   }

   for(int atom = 0; atom < num_atoms; atom++){
      const double r[3] = { x[atom], y[atom], z[atom] };
      int index[3];
      for(int k = 0; k < 3; k++){
         index[k] = 0;
         if(num_domains[k] > 1) index[k] = int((r[k] - origin[k]) / width[k]);
         index[k] = std::max(0, std::min(num_domains[k] - 1, index[k]));
      }
      const int domain = index[0] + num_domains[0] * (index[1] + num_domains[1] * index[2]);
      atom_domain[atom] = domain;
      atoms_in_domain[domain].push_back(atom);
   }

   //---------------------------------------------------------------------------
   // Check that domains of the same colour do not interact: every atom an atom
   // interacts with must be in the same domain or in a domain of another colour
   //---------------------------------------------------------------------------
   long long num_violations = 0;
   for(int atom = 0; atom < num_atoms; atom++){
      exchange::get_interacting_atoms(atom, interacting_atoms);
      const int di = atom_domain[atom];
      for(unsigned int n = 0; n < interacting_atoms.size(); n++){
         const int dj = atom_domain[interacting_atoms[n]];
         if(dj != di && domain_colour[dj] == domain_colour[di]) num_violations++;
      }
   }
   if(num_violations > 0){
      std::ostringstream message;
      message << "Programmer error: " << num_violations << " interactions between Monte Carlo domains of the same colour"
              << " (domain size " << min_size << " A, longest interaction " << r_max << " A)";
      err::fatal(message.str());
   }

   //---------------------------------------------------------------------------
   // Store the domains colour by colour (empty domains are left out)
   //---------------------------------------------------------------------------
   domain_start.clear();
   domain_atoms.clear();
   domain_start.push_back(0);
   for(int colour = 0; colour < 8; colour++){
      for(int domain = 0; domain < total_domains; domain++){
         if(domain_colour[domain] != colour || atoms_in_domain[domain].empty()) continue;
         domain_atoms.insert(domain_atoms.end(), atoms_in_domain[domain].begin(), atoms_in_domain[domain].end());
         domain_start.push_back(domain_atoms.size());
      }
   }
   if(int(domain_atoms.size()) != num_atoms) err::fatal("Programmer error: atoms missing from Monte Carlo domains");

   //---------------------------------------------------------------------------
   // Summary in the log file
   //---------------------------------------------------------------------------
   const int num_used_domains = domain_start.size() - 1;
   zlog << zTs() << "Monte Carlo site order: domains. Longest interaction " << r_max << " A, domains "
        << num_domains[0] << " x " << num_domains[1] << " x " << num_domains[2] << " of "
        << width[0] << " x " << width[1] << " x " << width[2] << " A, "
        << num_used_domains << " with atoms, " << double(num_atoms) / double(num_used_domains) << " atoms per domain" << std::endl;

   return;

}

} // end of internal namespace
} // end of montecarlo namespace
