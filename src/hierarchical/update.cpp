//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Andrea Meo and Richard F L Evans 2016. All rights reserved.
//
//------------------------------------------------------------------------------
//

// C++ standard library headers
#include <cmath>
#include <sstream>
#include <string>

// Vampire headers
#include "cells.hpp"
#include "constants.hpp"
#include "dipole.hpp"
#include "micromagnetic.hpp"
#include "vmpi.hpp"
#include "vutil.hpp"

// hierarchical module headers
#include "internal.hpp"

// alias internal hierarchical namespace for brevity
namespace ha = hierarchical::internal;

namespace hierarchical{

//------------------------------------------------------------------------------
// Function to update hierarchical cell magnetization and compute dipole field
//------------------------------------------------------------------------------
void update(std::vector <double>& x_spin_array, // atomic spin directions
            std::vector <double>& y_spin_array,
            std::vector <double>& z_spin_array,
            std::vector <double>& m_spin_array, // atomic spin moment
            std::vector < bool >& magnetic){ // is magnetic

   // update hierarchical magnetization in cells
   hierarchical::internal::calculate_hierarchical_magnetisation(x_spin_array, y_spin_array, z_spin_array, m_spin_array, magnetic);

   // instantiate timer
   vutil::vtimer_t timer;

   // start timer for the field loop
   timer.start();

   // Compute dipole fields for all cells with atoms (local cells)
   for(int lc = 0; lc < dipole::cells_num_local_cells; lc++){

      // get global cell ID from local cell list
      int cell_i = cells::cell_id_array[lc];

      // Store range of hierarchical cells contributing to dipole field for lc cell
      const int start = ha::interaction_list_start_index[lc];
      const int end = ha::interaction_list_end_index[lc];

      // Self demagnetisation factor multiplying m(i); a cell with no magnetic atoms (probe cell) has
      // zero volume and magnetisation, so it has no self term but still receives the field of the others
      const double V = cells::shared_volume[cell_i];
      double self_demag = 0.0;
      double mx_i = 0.0;
      double my_i = 0.0;
      double mz_i = 0.0;
      if( V > 0.0 ){
         const double eightPI_three_cell_volume = 8.0*M_PI/(3.0*V);
         self_demag = eightPI_three_cell_volume;

         // Cell magnetisation (Bohr magnetons) from level 0 of the hierarchical cells, whose ids are the cell ids
         mx_i = ha::mag_array_x[cell_i];
         my_i = ha::mag_array_y[cell_i];
         mz_i = ha::mag_array_z[cell_i];
      }
      // std::cout << cell_i << '\t' << mx_i << '\t' << my_i << '\t' << mz_i << std::endl;

      // Add self-demagnetisation as mu_0/4_PI * 8PI*m_cell/3V
      double field_x = self_demag * mx_i;
      double field_y = self_demag * my_i;
      double field_z = self_demag * mz_i;

      // Loop over all cells
      for(int j = start; j<end;j++){

         // get cell ID of neighbouring cell
         int cell_j = ha::interaction_list[j];

         const double mx = ha::mag_array_x[cell_j];
         const double my = ha::mag_array_y[cell_j];
         const double mz = ha::mag_array_z[cell_j];

         //    if (cell_i == 389)  std::cout << cell_j << '\t' << mx << '\t' << my << '\t' << mz<< "\t" << cell_i << '\t' << std::endl;
         //if (cell_i == 0)std::cout<< cell_i << '\t' << mx_i << '\t' << my_i << '\t' << mz_i << "\t" <<  cell_j << '\t' << mx << '\t' << my << '\t' << mz <<std::endl;

         // Compute dipole field contribution using dipole tensor
         field_x += (mx*ha::rij_tensor_xx[j] + my*ha::rij_tensor_xy[j] + mz*ha::rij_tensor_xz[j]);
         field_y += (mx*ha::rij_tensor_xy[j] + my*ha::rij_tensor_yy[j] + mz*ha::rij_tensor_yz[j]);
         field_z += (mx*ha::rij_tensor_xz[j] + my*ha::rij_tensor_yz[j] + mz*ha::rij_tensor_zz[j]);
         // std::cout << rij_tensor_xx[j] << '\t' << rij_tensor_xy[j] << '\t' << rij_tensor_xz[j] << '\t' << rij_tensor_yy[j] << '\t' << rij_tensor_yz[j] << '\t' << rij_tensor_zz[j] << '\t' <<std::endl;

      }
      //   std::cout <<"D\t" << cell_i << '\t' << dipole::cells_field_array_x[cell_i] <<'\t' << dipole::cells_field_array_y[cell_i] <<'\t' << dipole::cells_field_array_z[cell_i] <<std::endl;

      // Multiply Hdemg by mu_0/4pi * 1e30 * mu_B to account for normalisation of magnetisation and volume in angstrom
      ha::cell_field_x[lc] = field_x * constants::dipole_prefactor;
      ha::cell_field_y[lc] = field_y * constants::dipole_prefactor;
      ha::cell_field_z[lc] = field_z * constants::dipole_prefactor;

      // full size arrays for the modules that read every cell
      if(ha::full_cell_fields){
         dipole::cells_field_array_x[cell_i] = ha::cell_field_x[lc];
         dipole::cells_field_array_y[cell_i] = ha::cell_field_y[lc];
         dipole::cells_field_array_z[cell_i] = ha::cell_field_z[lc];
      }
      //std::cout << sim::time << '\t' << cell_i << '\t' << dipole::cells_field_array_x[cell_i] << '\t' << dipole::cells_field_array_y[cell_i] << '\t' << dipole::cells_field_array_z[cell_i] << '\t' << std::endl;
      //std::cout << "SP" << dipole::cells_field_array_x[cell_i] << "\t" << dipole::cells_field_array_y[cell_i] << '\t' << dipole::cells_field_array_z[cell_i]<< std::endl;
      //if (cell_i == 0) std::cout << sim::time << '\t' << cell_i << '\t' <<  dipole::cells_field_array_x[cell_i] << '\t' << dipole::cells_field_array_y[cell_i] << '\t' << dipole::cells_field_array_z[cell_i] << '\t' << std::endl;

   }

   timer.stop();
   ha::phase_time[ha::field_loop] = timer.elapsed_time();
   timer.start();

   // Each process has the fields of the cells holding its atoms; micromagnetic cells need all cells
   if(micromagnetic::discretisation_type > 0) dipole::gather_cell_fields();

   // Copy B-field from macrocell to atomistic spins, and the demagnetising field
   // mu_0 H = B - mu_0 M (self term -1/3 mu_0 M, as in the tensor solver) for the magnetostatic energy.
   // Non-magnetic sensor atoms (dipole:non-magnetic-sensors) lie outside the magnetic material, so they get
   // mu_0 H of their cell (equal to B in cells without magnetic atoms), not B
   for(int atom = 0; atom < vmpi::num_local_atoms; ++atom){
      const int cell = cells::atom_cell_id_array[atom];
      const int lc = ha::atom_local_cell[atom];
      if( !magnetic[atom] && !cells::probe_non_magnetic_cells ) continue;
      // field of the atom's cell: local cell arrays, or the gathered full arrays for a cell that is not local
      // (micromagnetic cells only)
      const double bx = lc >= 0 ? ha::cell_field_x[lc] : dipole::cells_field_array_x[cell];
      const double by = lc >= 0 ? ha::cell_field_y[lc] : dipole::cells_field_array_y[cell];
      const double bz = lc >= 0 ? ha::cell_field_z[lc] : dipole::cells_field_array_z[cell];
      // mu_0 H = B - mu_0 M of the cell (cells without magnetic atoms have no volume and no moment)
      const double volume = cells::shared_volume[cell];
      const double mu0_m = volume > 0.0 ? 4.0 * M_PI * constants::dipole_prefactor / volume : 0.0;
      const double hx = bx - mu0_m * ha::mag_array_x[cell];
      const double hy = by - mu0_m * ha::mag_array_y[cell];
      const double hz = bz - mu0_m * ha::mag_array_z[cell];
      dipole::atom_dipolar_field_array_x[atom] = magnetic[atom] ? bx : hx;
      dipole::atom_dipolar_field_array_y[atom] = magnetic[atom] ? by : hy;
      dipole::atom_dipolar_field_array_z[atom] = magnetic[atom] ? bz : hz;
      dipole::atom_mu0demag_field_array_x[atom] = hx;
      dipole::atom_mu0demag_field_array_y[atom] = hy;
      dipole::atom_mu0demag_field_array_z[atom] = hz;
   }

   timer.stop();
   ha::phase_time[ha::field_distribution] = timer.elapsed_time();

   // Optionally output dipole update time to log file (commented due to call frequency of this function)
   //std::cout << "\tdone! [ " << timer.elapsed_time() << " s ]" << std::endl;
   //zlog << zTs() <<  "\tDIPOLE UPDATE. Time taken: " << timer.elapsed_time() << " s"<< std::endl;
   //std::cout << "dipole update time " << timer.elapsed_time() << " s" << std::endl;

   dipole::output_dipole_fields();

   return;

} // end of update function

//------------------------------------------------------------------------------
// Function returning the time of each phase of the last update (slowest process)
//------------------------------------------------------------------------------
std::string update_phase_times(){

   // field loop time per interaction on this process (ns), to separate load imbalance from per-interaction cost
   const double field_time = ha::phase_time[ha::field_loop];
   const double num_interactions = ha::interaction_list.size();
   const double ns_per_interaction = num_interactions > 0 ? 1.0e9 * field_time / num_interactions : 0.0;

   // phases of the moment reduction: the min over ranks (over region leaders for the allreduce) is the cost
   // without waiting, the max includes the wait for the slowest rank
   const vmpi::shared_sum_t& red = ha::mag_reduction;
   const bool leader = vmpi::my_shared_rank == 0;
   const double not_leader = 1.0e30; // excluded from the minimum

   std::ostringstream times;
   times << " upward_s="     << vmpi::reduce_max(ha::phase_time[ha::upward_pass])
         << " reduce_s="     << vmpi::reduce_max(ha::phase_time[ha::moment_reduction]);
   if(ha::moment_exchange == ha::moment_exchange_t::point_to_point) times << ha::moment_exchange_phase_times(); // exchange.cpp
   else times
         << " reduce_gather_s="        << vmpi::reduce_max(red.phase_time[red.gather])
         << " reduce_gather_min_s="    << vmpi::reduce_min(red.phase_time[red.gather])
         << " reduce_add_s="           << vmpi::reduce_max(red.phase_time[red.add])
         << " reduce_allreduce_s="     << vmpi::reduce_max(red.phase_time[red.allreduce])
         << " reduce_allreduce_min_s=" << vmpi::reduce_min(leader ? red.phase_time[red.allreduce] : not_leader)
         << " reduce_barrier_s="       << vmpi::reduce_max(red.phase_time[red.barrier])
         << " reduce_barrier_min_s="   << vmpi::reduce_min(red.phase_time[red.barrier]);
   times << " field_s="      << vmpi::reduce_max(field_time)
         << " distribute_s=" << vmpi::reduce_max(ha::phase_time[ha::field_distribution])
         << " field_min_s="  << vmpi::reduce_min(field_time)
         << " field_mean_s=" << vmpi::reduce_sum(field_time) / double(vmpi::num_processors)
         << " field_ns_per_interaction_min=" << vmpi::reduce_min(ns_per_interaction)
         << " field_ns_per_interaction_max=" << vmpi::reduce_max(ns_per_interaction);

   return times.str();

}

} // end of hierarchical namespace
