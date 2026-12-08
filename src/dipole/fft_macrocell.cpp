//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Sarah Jenkins, Andrea Meo and Richard F L Evans 2017.
//   All rights reserved.
//
//------------------------------------------------------------------------------
//

// C++ standard library headers
#include <cmath>
#include <iostream>
#include <sstream>
#include <vector>

// Vampire headers
#include "cells.hpp"
#include "constants.hpp"
#include "dipole.hpp"
#include "errors.hpp"
#include "sim.hpp"
#include "vio.hpp"
#include "vmpi.hpp"
#include "vutil.hpp"

#ifdef FFT
#include <fftw3.h>
#endif

// dipole module headers
#include "internal.hpp"

namespace dipole{

   namespace internal{

      //------------------------------------------------------------------------------
      // Macrocell dipole field using a Fast Fourier Transform
      //------------------------------------------------------------------------------
      // The field of cell i is the same as for the tensor solver,
      //
      //    B_i = prefactor [ (8 pi / 3 V_i) m_i + sum_j T(r_ij) . m_j ]
      //
      // with m the cell moments (muB), V_i the magnetic volume of cell i and the
      // self term (2/3) mu_0 M. Here T is the point dipole tensor
      //
      //    T(r) = (3 r r - r^2 I) / r^5,    T(0) = 0,
      //
      // between the centres of the cells of the regular cell grid (macro-cell-size),
      // which depends only on r_ij, so the sum is a convolution and is calculated
      // with FFTs:
      //
      //    sum_j T(r_ij) . m_j = iFFT[ FFT(T) . FFT(m) ]
      //
      // The tensor solver instead uses exact tensors from the atomic positions for
      // cells within dipole:cutoff-radius, the intra-cell tensor, and the centres of
      // mass of the cells. In non-periodic directions the grid is doubled with zero
      // padding, so the circular convolution of the FFT equals the linear sum. In
      // periodic directions the grid is not padded and each pair interacts with its
      // nearest image only. mu_0 H = B - mu_0 M of each cell uses the self term
      // -(4 pi / 3 V_i) m_i instead.
      //
      // Every process calculates the field of all cells from the cell moments of all
      // processes (cells::mag) and sets the fields of its own atoms.
      //------------------------------------------------------------------------------

      #ifdef FFT
      namespace {

         bool fft_initialised = false;

         int num_cells_x = 0; // number of cells in x, y, z
         int num_cells_y = 0;
         int num_cells_z = 0;
         int Nx = 0;          // FFT grid size in x, y, z (doubled in non-periodic directions)
         int Ny = 0;
         int Nz = 0;
         int num_real = 0;    // number of real space grid points, Nx Ny Nz
         int num_complex = 0; // number of k-space grid points of the real to complex transform, Nx Ny (Nz/2+1)

         double* M_r = nullptr;       // cell moments on the grid (3 interleaved components, muB)
         double* H_r = nullptr;       // sum_j T(r_ij) . m_j on the grid (3 interleaved components)
         fftw_complex* M_k = nullptr; // transformed moments
         fftw_complex* H_k = nullptr; // transformed field
         fftw_complex* T_k = nullptr; // transformed tensor (6 interleaved components xx, xy, xz, yy, yz, zz)

         fftw_plan plan_M;
         fftw_plan plan_H;

         std::vector<int> grid_index; // grid point of each cell

      }
      #endif

      //-----------------------------------------------------------------------------
      // Function to initialise the macrocell FFT dipole solver
      //-----------------------------------------------------------------------------
      void initialize_fft_solver(){

         #ifdef FFT

            // cell size (Angstroms)
            const double cs[3] = {cells::macro_cell_size_x, cells::macro_cell_size_y, cells::macro_cell_size_z};

            // number of cells in x, y and z, as in cells::initialize; cells are numbered (i ny + j) nz + k
            num_cells_x = static_cast<int>(ceil((cs::system_dimensions[0]+0.01)/cs[0]));
            num_cells_y = static_cast<int>(ceil((cs::system_dimensions[1]+0.01)/cs[1]));
            num_cells_z = static_cast<int>(ceil((cs::system_dimensions[2]+0.01)/cs[2]));

            if(num_cells_x*num_cells_y*num_cells_z != cells::num_cells){
               std::ostringstream message;
               message << "Programmer error - the FFT dipole solver grid of " << num_cells_x << " x " << num_cells_y << " x " << num_cells_z
                       << " cells does not match the " << cells::num_cells << " cells of the cells module.";
               err::fatal(message.str());
            }

            // pad non-periodic directions so that the circular convolution equals the linear sum
            Nx = cs::pbc[0] ? num_cells_x : 2*num_cells_x;
            Ny = cs::pbc[1] ? num_cells_y : 2*num_cells_y;
            Nz = cs::pbc[2] ? num_cells_z : 2*num_cells_z;

            num_real    = Nx*Ny*Nz;
            num_complex = Nx*Ny*(Nz/2+1);

            // allocate arrays
            M_r = (double*) fftw_malloc(sizeof(double) * 3 * num_real);
            H_r = (double*) fftw_malloc(sizeof(double) * 3 * num_real);
            M_k = (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * 3 * num_complex);
            H_k = (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * 3 * num_complex);
            T_k = (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * 6 * num_complex);
            double* T_r = (double*) fftw_malloc(sizeof(double) * 6 * num_real);

            const double mem = (double(num_real) * 12.0 * sizeof(double) + double(num_complex) * 12.0 * sizeof(fftw_complex)) / 1.0e6;
            zlog << zTs() << "Macrocell FFT dipole solver: " << num_cells_x << " x " << num_cells_y << " x " << num_cells_z << " cells, FFT grid "
                 << Nx << " x " << Ny << " x " << Nz << ", " << mem << " MB of RAM during initialisation" << std::endl;
            std::cout     << "Macrocell FFT dipole field calculation has been enabled and requires " << mem << " MB of RAM" << std::endl;

            // test builds plan with FFTW_ESTIMATE, which always picks the same algorithm, so results are reproducible
            #ifdef FFTW_ESTIMATE_PLANS
               const unsigned int plan_flags = FFTW_ESTIMATE;
            #else
               const unsigned int plan_flags = FFTW_MEASURE;
            #endif

            // plans for 3 (moments, fields) or 6 (tensor) interleaved components
            int n[3] = {Nx, Ny, Nz};
            int nk[3] = {Nx, Ny, Nz/2+1};
            plan_M = fftw_plan_many_dft_r2c(3, n, 3, M_r, n, 3, 1, M_k, nk, 3, 1, plan_flags);
            plan_H = fftw_plan_many_dft_c2r(3, n, 3, H_k, nk, 3, 1, H_r, n, 3, 1, plan_flags);
            fftw_plan plan_T = fftw_plan_many_dft_r2c(3, n, 6, T_r, n, 6, 1, T_k, nk, 6, 1, FFTW_ESTIMATE);

            // point dipole tensor between grid points, normalised by the number of grid points (FFTW does not
            // normalise the inverse transform)
            for(int i = 0; i < Nx; i++){
               for(int j = 0; j < Ny; j++){
                  for(int k = 0; k < Nz; k++){

                     const int index = 6*(k + Nz*(j + Ny*i));

                     // displacement of grid point (i,j,k) from the origin, wrapped to -N/2 .. N/2
                     const double rx = cs[0]*double(i <= Nx/2 ? i : i - Nx);
                     const double ry = cs[1]*double(j <= Ny/2 ? j : j - Ny);
                     const double rz = cs[2]*double(k <= Nz/2 ? k : k - Nz);
                     const double r2 = rx*rx + ry*ry + rz*rz;

                     if(i == 0 && j == 0 && k == 0){
                        for(int c = 0; c < 6; c++) T_r[index + c] = 0.0;
                        continue;
                     }

                     const double r = sqrt(r2);
                     const double ir5 = 1.0/(r2*r2*r*double(num_real));

                     T_r[index + 0] = (3.0*rx*rx - r2)*ir5;
                     T_r[index + 1] = (3.0*rx*ry     )*ir5;
                     T_r[index + 2] = (3.0*rx*rz     )*ir5;
                     T_r[index + 3] = (3.0*ry*ry - r2)*ir5;
                     T_r[index + 4] = (3.0*ry*rz     )*ir5;
                     T_r[index + 5] = (3.0*rz*rz - r2)*ir5;

                  }
               }
            }

            fftw_execute(plan_T);
            fftw_destroy_plan(plan_T);
            fftw_free(T_r);

            // grid point of each cell
            grid_index.resize(cells::num_cells);
            for(int cell = 0; cell < cells::num_cells; cell++){
               const int i = cell/(num_cells_y*num_cells_z);
               const int j = (cell/num_cells_z) % num_cells_y;
               const int k = cell % num_cells_z;
               grid_index[cell] = k + Nz*(j + Ny*i);
            }

            // cell field arrays (all cells)
            dipole::cells_field_array_x.assign(cells::num_cells, 0.0);
            dipole::cells_field_array_y.assign(cells::num_cells, 0.0);
            dipole::cells_field_array_z.assign(cells::num_cells, 0.0);
            dipole::cells_mu0Hd_field_array_x.assign(cells::num_cells, 0.0);
            dipole::cells_mu0Hd_field_array_y.assign(cells::num_cells, 0.0);
            dipole::cells_mu0Hd_field_array_z.assign(cells::num_cells, 0.0);

            fft_initialised = true;

         #endif

         return;

      }

      //-----------------------------------------------------------------------------
      // Function to update the dipole field with the macrocell FFT solver
      //-----------------------------------------------------------------------------
      void update_field_fft(){

         #ifdef FFT

            if(!fft_initialised) err::fatal("Programmer error - the FFT dipole solver has been called but not initialised.");

            // cell moments (J/T, all cells on all processes)
            cells::mag();

            // moments on the grid (muB), zero elsewhere
            for(int i = 0; i < 3*num_real; i++) M_r[i] = 0.0;
            for(int cell = 0; cell < cells::num_cells; cell++){
               const int g = 3*grid_index[cell];
               M_r[g + 0] = cells::mag_array_x[cell]*constants::i_muB;
               M_r[g + 1] = cells::mag_array_y[cell]*constants::i_muB;
               M_r[g + 2] = cells::mag_array_z[cell]*constants::i_muB;
            }

            fftw_execute(plan_M);

            // H_k = T_k . M_k (T symmetric)
            for(int q = 0; q < num_complex; q++){

               const double txx_r = T_k[6*q+0][0], txx_i = T_k[6*q+0][1];
               const double txy_r = T_k[6*q+1][0], txy_i = T_k[6*q+1][1];
               const double txz_r = T_k[6*q+2][0], txz_i = T_k[6*q+2][1];
               const double tyy_r = T_k[6*q+3][0], tyy_i = T_k[6*q+3][1];
               const double tyz_r = T_k[6*q+4][0], tyz_i = T_k[6*q+4][1];
               const double tzz_r = T_k[6*q+5][0], tzz_i = T_k[6*q+5][1];

               const double mx_r = M_k[3*q+0][0], mx_i = M_k[3*q+0][1];
               const double my_r = M_k[3*q+1][0], my_i = M_k[3*q+1][1];
               const double mz_r = M_k[3*q+2][0], mz_i = M_k[3*q+2][1];

               H_k[3*q+0][0] = txx_r*mx_r - txx_i*mx_i + txy_r*my_r - txy_i*my_i + txz_r*mz_r - txz_i*mz_i;
               H_k[3*q+0][1] = txx_r*mx_i + txx_i*mx_r + txy_r*my_i + txy_i*my_r + txz_r*mz_i + txz_i*mz_r;
               H_k[3*q+1][0] = txy_r*mx_r - txy_i*mx_i + tyy_r*my_r - tyy_i*my_i + tyz_r*mz_r - tyz_i*mz_i;
               H_k[3*q+1][1] = txy_r*mx_i + txy_i*mx_r + tyy_r*my_i + tyy_i*my_r + tyz_r*mz_i + tyz_i*mz_r;
               H_k[3*q+2][0] = txz_r*mx_r - txz_i*mx_i + tyz_r*my_r - tyz_i*my_i + tzz_r*mz_r - tzz_i*mz_i;
               H_k[3*q+2][1] = txz_r*mx_i + txz_i*mx_r + tyz_r*my_i + tyz_i*my_r + tzz_r*mz_i + tzz_i*mz_r;

            }

            fftw_execute(plan_H);

            // cell fields: grid sum plus the self term of each cell with magnetic atoms (Tesla)
            const double prefactor = constants::dipole_prefactor;
            for(int cell = 0; cell < cells::num_cells; cell++){

               const int g = 3*grid_index[cell];
               double self_B = 0.0;
               double self_Hd = 0.0;
               if(dipole::internal::cells_num_atoms_in_cell[cell] > 0){
                  const double eight_pi_three_volume = 8.0*M_PI/(3.0*dipole::internal::cells_volume_array[cell]);
                  self_B  = eight_pi_three_volume;
                  self_Hd = -0.5*eight_pi_three_volume;
               }

               const double mx = M_r[g + 0];
               const double my = M_r[g + 1];
               const double mz = M_r[g + 2];

               dipole::cells_field_array_x[cell] = prefactor*(H_r[g + 0] + self_B*mx);
               dipole::cells_field_array_y[cell] = prefactor*(H_r[g + 1] + self_B*my);
               dipole::cells_field_array_z[cell] = prefactor*(H_r[g + 2] + self_B*mz);

               dipole::cells_mu0Hd_field_array_x[cell] = prefactor*(H_r[g + 0] + self_Hd*mx);
               dipole::cells_mu0Hd_field_array_y[cell] = prefactor*(H_r[g + 1] + self_Hd*my);
               dipole::cells_mu0Hd_field_array_z[cell] = prefactor*(H_r[g + 2] + self_Hd*mz);

            }

            // copy the cell fields to the atoms and write the cell fields if requested
            dipole::internal::copy_cell_fields_to_atoms();
            dipole::output_dipole_fields();

         #endif

         return;

      }

      //-----------------------------------------------------------------------------
      // Function to release the memory of the macrocell FFT solver
      //-----------------------------------------------------------------------------
      void finalize_fft_solver(){

         #ifdef FFT
            if(!fft_initialised) return;

            fftw_destroy_plan(plan_M);
            fftw_destroy_plan(plan_H);

            fftw_free(M_r);
            fftw_free(H_r);
            fftw_free(M_k);
            fftw_free(H_k);
            fftw_free(T_k);

            fft_initialised = false;
         #endif

         return;

      }

   } // end of internal namespace

} // end of dipole namespace
