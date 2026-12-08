//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Andrea Meo and Richard F L Evans 2016. All rights reserved.
//
//------------------------------------------------------------------------------
//

#ifndef DIPOLE_INTERNAL_H_
#define DIPOLE_INTERNAL_H_
//
//---------------------------------------------------------------------
// This header file defines shared internal data structures and
// functions for the dipole module. These functions and
// variables should not be accessed outside of this module.
//---------------------------------------------------------------------

// C++ standard library headers
#include <cstdint>
#include <string>
#include <vector>

// Vampire headers
#include "dipole.hpp"
#ifdef FFT
#include <fftw3.h>
#endif
namespace dipole{

   namespace internal{

      //-------------------------------------------------------------------------
      // Internal data type definitions
      //-------------------------------------------------------------------------

      //-------------------------------------------------------------------------
      // Internal shared variables
      //-------------------------------------------------------------------------
      extern bool initialised;
      extern bool output_atomistic_dipole_field; // flag to toggle output of atomic resolution dipole field
      extern bool output_dipole_field; // flag to toggle output of dipole field
      extern bool output_timings; // log the build and update times and memory use (DIPOLE_SCALING, MEMORY_CHECKPOINT)

      // parameters for atomistic calculation
      extern double atomistic_atomic_volume; // volume of each magnetic moment for atomistic self term

      // enumerated list of different dipole solvers
      enum solver_t{
         macrocell      = 0, // original bare macrocell method (cheap but inaccurate)
         tensor         = 1, // new macrocell with tensor including local corrections
         //multipole    = 2, // bare macrocell but with multipole expansion
         hierarchical   = 3, // new macrocell with tensor including local corrections and nearfield multipole
         atomistic      = 4, // atomistic dipole dipole (too slow for anything over 1000 atoms)
         fft            = 5, // fft method wit tranlational invariance
         atomisticfft   = 6   // atomistic dipole dipole with fft
      };

      extern std::vector < int > cell_dx;
      extern std::vector < int > cell_dy;
      extern std::vector < int > cell_dz;

      extern std::vector < std::vector < std::vector<int> > > idarray;

      extern solver_t solver;

      extern int update_time; /// last update time
      extern bool update_rate_set; // dipole:field-update-rate given in the input file
      extern bool non_magnetic_sensors; // calculate the field at kept non-magnetic atoms (dipole:non-magnetic-sensors)

      extern const double prefactor; // 1e-7/1e30

      extern std::vector <std::vector < double > > rij_tensor_xx;
      extern std::vector <std::vector < double > > rij_tensor_xy;
      extern std::vector <std::vector < double > > rij_tensor_xz;

      extern std::vector <std::vector < double > > rij_tensor_yy;
      extern std::vector <std::vector < double > > rij_tensor_yz;
      extern std::vector <std::vector < double > > rij_tensor_zz;

      extern bool on_the_fly_tensors;
      extern double otf_cutoff;
      extern std::vector<int> otf_global_atoms_in_cell_count;
      extern std::vector<double> otf_cells_pos_and_mom_array;
      extern std::vector<int> otf_list_of_cells_with_atoms;
      extern std::vector< std::vector<double> > otf_atoms_in_cells_array;

      extern int num_atoms;
      extern std::vector < int > atom_type_array;
      extern std::vector < int > atom_cell_id_array;

      // aliased functions so existing dipole::internal:: uses keep working
      using dipole::cells_num_cells;
      using dipole::cells_num_local_cells;
      using dipole::cells_volume_array;

      extern std::vector <int>  cells_local_cell_array;
      extern std::vector <int>  cells_num_atoms_in_cell;

      extern std::vector<double> cells_pos_and_mom_array;
      extern std::vector < int > proc_cell_index_array1D;

      //------------------------------------------------------------------------
      // data structures for atomistic solver
      // (copy of all atom positions and spins on all processors)
      //------------------------------------------------------------------------

      extern int num_local_atoms; // number of local atoms (my processor)
      extern int total_num_atoms; // number of total atoms (all processors)

      // arrays to store atomic coordinates
      extern std::vector <double> cx;
      extern std::vector <double> cy;
      extern std::vector <double> cz;

      // arrays to store atomic spins
      extern std::vector <double> sx;
      extern std::vector <double> sy;
      extern std::vector <double> sz;
      extern std::vector <double> sm;

      // arrays for calculating displacements for parallelisation
      extern std::vector <int> receive_counts;
      extern std::vector <int> receive_displacements;

      //FFT arrays

      #ifdef FFT
         extern fftw_plan MxP,MyP,MzP;
         extern fftw_plan HxP,HyP,HzP;
         extern fftw_complex *N2xx0; //3D Array for dipolar field
         extern fftw_complex *N2xy0;
         extern fftw_complex *N2xz0;

         extern fftw_complex *N2yx0; //3D Array for dipolar field
         extern fftw_complex *N2yy0;
         extern fftw_complex *N2yz0;

         extern fftw_complex *N2zx0; //3D Array for dipolar field
         extern fftw_complex *N2zy0;
         extern fftw_complex *N2zz0;

         extern fftw_complex *N2xx; //3D Array for dipolar field
         extern fftw_complex *N2xy;
         extern fftw_complex *N2xz;

         extern fftw_complex *N2yx; //3D Array for dipolar field
         extern fftw_complex *N2yy;
         extern fftw_complex *N2yz;

         extern fftw_complex *N2zx; //3D Array for dipolar field
         extern fftw_complex *N2zy;
         extern fftw_complex *N2zz;

         extern fftw_complex *Mx_in; //3D Array for dipolar field
         extern fftw_complex *My_in;
         extern fftw_complex *Mz_in;

         extern fftw_complex *Hx_in; //3D Array for dipolar field
         extern fftw_complex *Hy_in;
         extern fftw_complex *Hz_in;

         extern fftw_complex *Mx_out; //3D Array for dipolar field
         extern fftw_complex *My_out;
         extern fftw_complex *Mz_out;

         extern fftw_complex *Hx_out; //3D Array for dipolar field
         extern fftw_complex *Hy_out;
         extern fftw_complex *Hz_out;

         extern unsigned int num_macro_cells_x;
         extern unsigned int num_macro_cells_y;
         extern unsigned int num_macro_cells_z;
         extern unsigned int eight_num_cells;
      #endif

      extern void update_field_fft();
      void copy_cell_fields_to_atoms();
      void initialize_fft_solver(const int num_local_cells,
                                 const std::vector<int>& local_cell_array,
                                 const std::vector<int>& num_atoms_in_cell,
                                 const std::vector<int>& num_atoms_in_cell_global,
                                 const std::vector < std::vector <int> >& index_atoms_array,
                                 const std::vector<double>& atom_coords_x,
                                 const std::vector<double>& atom_coords_y,
                                 const std::vector<double>& atom_coords_z);
      void finalize_fft_solver();

      //-------------------------------------------------------------------------
      // Atomistic FFT solver (fft_atomistic.cpp, with the serial and parallel
      // versions of the grid decomposition and communication in
      // fft_atomistic_serial.cpp and fft_atomistic_parallel.cpp)
      //-------------------------------------------------------------------------
      namespace atomistic_fft{

         #ifdef FFT

            extern bool initialised;

            extern int num_sites;         // number of source sites (holding magnetic atoms)
            extern int num_sensor_sites;  // number of sensor sites (holding only non-magnetic sensor atoms)
            extern int num_pairs;         // number of source site pairs s <= t
            extern int Nx, Ny, Nz;        // grid size in unit cells (padded along open directions)
            extern int Nz_padded;         // real space size of the last dimension, 2 (Nz/2+1)
            extern int64_t num_local_real; // number of real space grid points (padded) on this process
            extern int64_t num_local_k;    // number of wave vectors on this process

            extern double*       M_r; // real space moments, [x][y][z][source site][component]
            extern double*       H_r; // real space field,   [x][y][z][source site, then sensor site][component]
            extern fftw_complex* M_k; // k-space moments,    [k][source site][component]
            extern fftw_complex* H_k; // k-space field,      [k][source site, then sensor site][component]
            extern fftw_complex* K_k; // k-space source tensors, [k][pair][6 components]
            extern fftw_complex* S_k; // k-space sensor tensors, [k][sensor site][source site][6 components]

            extern fftw_plan plan_M; // forward transform of the moments
            extern fftw_plan plan_H; // inverse transform of the fields

            extern std::vector<int>    pair_index;  // index of the stored pair (min(s,t), max(s,t)) for sites s, t
            extern std::vector<double> atom_moment; // atomic moment (bohr magnetons), zero for non-magnetic materials

            // exchange of moments and fields between the atoms of this process and the grid points
            // held by each process (in serial a copy)
            extern std::vector<int>     send_atoms;      // local atoms sent, ordered by the process holding them
            extern std::vector<int>     atom_send_index; // position of each local atom in send_atoms (-1 if not sent)
            extern std::vector<int64_t> recv_m_offset;   // offset in M_r of each atom received (-1 for sensors)
            extern std::vector<int64_t> recv_h_offset;   // offset in H_r of each atom received
            extern std::vector<double>  send_buffer;     // 3 values per atom sent
            extern std::vector<double>  recv_buffer;     // 3 values per atom received

            extern int count;         // number of field updates
            extern double total_time; // total time of the field updates (s)

            //----------------------------------------------------------------------
            // Grid decomposition and communication, with serial and parallel versions
            //----------------------------------------------------------------------
            void initialize_fftw();
            void finalize_fftw();
            void stop_on_error(const std::string& message);
            void combine_site_search(int64_t cmin[3], int64_t cmax[3], std::vector<int>& magnetic_atoms_on_site,
                                     std::vector<int>& sensor_atoms_on_site);
            void slab_decomposition(int64_t& local_nx, int64_t& local_x_start);
            void grid_point_process(const int64_t x, int& process, int64_t& x_local);
            void setup_exchange(const std::vector<int>& atom_process, const std::vector<int64_t>& atom_m_offset,
                                const std::vector<int64_t>& atom_h_offset);
            void exchange_moments();
            void exchange_fields();
            double max_over_processes(const double value);
            int64_t local_complex_size(const int howmany);
            fftw_plan plan_forward(const int howmany, double* in, fftw_complex* out, const unsigned flags);
            fftw_plan plan_inverse(const int howmany, fftw_complex* in, double* out, const unsigned flags);

         #endif

         void initialize_atomistic_fft_solver();
         void update_field_atomistic_fft(const std::vector<double>& x_spin_array, // atomic spin directions
                                         const std::vector<double>& y_spin_array,
                                         const std::vector<double>& z_spin_array);
         void finalize_atomistic_fft_solver();

      }


      //-------------------------------------------------------------------------
      // Internal function declarations
      //-------------------------------------------------------------------------
      //void write_macrocell_data();
      int hierarchical_mag();
      extern void update_field();

      void allocate_memory(const int cells_num_local_cells, const int cells_num_cells);

      // Human-readable name for the active solver, for scaling-study log output
      const char* dipole_solver_name();

      void initialize_tensor_solver(const int cells_num_atoms_in_unit_cell,
                                    int cells_num_cells, /// number of macrocells
                                    int cells_num_local_cells, /// number of local macrocells
                                    const double cells_macro_cell_size,
                                    std::vector <int>& cells_local_cell_array,
                                    std::vector <int>& cells_num_atoms_in_cell, /// number of atoms in each cell
                                    std::vector <int>& cells_num_atoms_in_cell_global, /// number of atoms in each cell
                                    std::vector < std::vector <int> >& cells_index_atoms_array,
                                    std::vector<double>& cells_volume_array,
                                    std::vector<double>& cells_pos_and_mom_array, // array to store positions and moment of cells
                                    std::vector < std::vector <double> >& cells_atom_in_cell_coords_array_x,
                                    std::vector < std::vector <double> >& cells_atom_in_cell_coords_array_y,
                                    std::vector < std::vector <double> >& cells_atom_in_cell_coords_array_z,
                                    std::vector<int>& atom_type_array,
                                    std::vector<int>& atom_cell_id_array,
                                    std::vector<double>& atom_coords_x, //atomic coordinates
                                    std::vector<double>& atom_coords_y,
                                    std::vector<double>& atom_coords_z,
                                    int num_atoms);

      // tensor row of cell celli (interactions with every cell) stored in rij_tensor_*[row]
      void compute_tensor_row(const int celli,
                              const int row,
                              const double cutoff,
                              const std::vector<int>& global_atoms_in_cell_count,
                              const std::vector<double>& cells_pos_and_mom_array,
                              const std::vector<int>& list_of_cells_with_atoms,
                              const std::vector< std::vector<double> >& atoms_in_cells_array);

      // new version of inter tensor method
      void compute_inter_tensor(const int celli,                                                // global ID of cell i
                                const int cellj,                                                // global ID of cell i
                                const int lc,                                                   // local cell ID
                                const double cutoff,                                            // cutoff range for dipole tensor construction (Angstroms)
                                const std::vector<int>& global_atoms_in_cell_count,             // number of atoms in each cell (all CPUs)
                                const std::vector<double>& cells_pos_and_mom_array,             // array of positions and cell moments
                                const std::vector<int>& list_of_cells_with_atoms,               // list of cells to access atoms
                                const std::vector< std::vector<double> >& atoms_in_cells_array  // output array of positions and moments of atoms in cells
                               );

      void compute_intra_tensor(const int celli,                                                // global ID of cell i
                                const int cellj,                                                // global ID of cell i
                                const int lc,                                                   // local cell ID
                                const std::vector<int>& global_atoms_in_cell_count,             // number of atoms in each cell (all CPUs)
                                const std::vector<int>& list_of_cells_with_atoms,               // list of cells to access atoms
                                const std::vector< std::vector<double> >& atoms_in_cells_array  // output array of positions and moments of atoms in cells
                               );

      void initialize_macrocell_solver(const int cells_num_atoms_in_unit_cell,
                                       int cells_num_cells, /// number of macrocells
                                       int cells_num_local_cells, /// number of local macrocells
                                       const double cells_macro_cell_size,
                                       std::vector <int>& cells_local_cell_array,
                                       std::vector <int>& cells_num_atoms_in_cell, /// number of atoms in each cell
                                       std::vector <int>& cells_num_atoms_in_cell_global, /// number of atoms in each cell
                                       std::vector < std::vector <int> >& cells_index_atoms_array,
                                       std::vector<double>& cells_volume_array,
                                       std::vector<double>& cells_pos_and_mom_array, // array to store positions and moment of cells
                                       std::vector < std::vector <double> >& cells_atom_in_cell_coords_array_x,
                                       std::vector < std::vector <double> >& cells_atom_in_cell_coords_array_y,
                                       std::vector < std::vector <double> >& cells_atom_in_cell_coords_array_z,
                                       std::vector<int>& atom_type_array,
                                       std::vector<int>& atom_cell_id_array,
                                       std::vector<double>& atom_coords_x, //atomic coordinates
                                       std::vector<double>& atom_coords_y,
                                       std::vector<double>& atom_coords_z,
                                       int num_atoms);

      void initialize_atomistic_solver(int num_atoms,                      // number of atoms (only correct in serial)
                                       std::vector<double>& x_coord_array, // atomic corrdinates (angstroms)
                                       std::vector<double>& y_coord_array,
                                       std::vector<double>& z_coord_array,
                                       std::vector<double>& moments_array, // atomistic magnetic moments (bohr magnetons)
                                       std::vector<int>& mat_id_array);    // atom material ID

      void calculate_atomistic_dipole_field(std::vector<double>& x_spin_array, // atomic spin directions
                                            std::vector<double>& y_spin_array,
                                            std::vector<double>& z_spin_array);

      //-----------------------------------------------------------------------------
      // Function to send receive cells data to other cpus
      //-----------------------------------------------------------------------------
      int send_recv_cells_data(std::vector<int>& proc_cell_index_array1D,
                               std::vector< std::vector <double> >& cells_atom_in_cell_coords_array_x,
                               std::vector< std::vector <double> >& cells_atom_in_cell_coords_array_y,
                               std::vector< std::vector <double> >& cells_atom_in_cell_coords_array_z,
                               std::vector< std::vector <int> >& cells_index_atoms_array,
                               std::vector<double>& cells_pos_and_mom_array,
                               std::vector<int>& cells_num_atoms_in_cell,
                               std::vector<int>& cells_cell_id_array,
                               std::vector<int>& cells_local_cell_array,
                               int cells_num_local_cells,
                               int cells_num_cells);

      //-----------------------------------------------------------------------------
      // Function to send receive atoms data to other cpus
      //-----------------------------------------------------------------------------
      int send_recv_atoms_data(std::vector<int>& proc_cell_index_array2D,
                               std::vector<int>& cell_id_array,
                               std::vector<int>& cells_local_cell_array,
                               std::vector<double>& atom_pos_x,
                               std::vector<double>& atom_pos_y,
                               std::vector<double>& atom_pos_z,
                               std::vector<int>& atom_type_array,
                               std::vector< std::vector <double> >& cells_atom_in_cell_coords_array_x,
                               std::vector< std::vector <double> >& cells_atom_in_cell_coords_array_y,
                               std::vector< std::vector <double> >& cells_atom_in_cell_coords_array_z,
                               std::vector< std::vector <int> >& cells_index_atoms_array,
                               std::vector<double>& cells_pos_and_mom_array,
                               std::vector<int>& cells_num_atoms_in_cell,
                               int cells_num_local_cells,
                               int cells_num_cells,
                               double cells_macro_cell_size);

      //----------------------------------------------------------------
      //Function to sort cells/atoms data after sharing
      //----------------------------------------------------------------
      int sort_data(std::vector<int>& proc_cell_index_array1D,
                  std::vector<int>& cells_cell_id_array,
                  std::vector< std::vector <double> >& cells_atom_in_cell_coords_array_x,
                  std::vector< std::vector <double> >& cells_atom_in_cell_coords_array_y,
                  std::vector< std::vector <double> >& cells_atom_in_cell_coords_array_z,
                  std::vector< std::vector <int> >& cells_index_atoms_array,
                  std::vector<double>& cells_pos_and_mom_array,
                  std::vector<int>& cells_num_atoms_in_cell,
                  int cells_num_local_cells,
                  int cells_num_cells);

      void initialise_atomistic_cell_data(const int num_cells,
                                          const int num_local_cells,
                                          const double cutoff,                                         // cutoff range for dipole tensor construction (Angstroms)
                                          const std::vector<int>& num_atoms_in_cell,                   // number of atoms in each cell (local CPU)
                                          const std::vector<int>& list_of_local_cells,                 // numerical list of cells containing atoms on local processor
                                          const std::vector<int>& global_atoms_in_cell_count,          // number of atoms in each cell (all CPUs)
                                          const std::vector<double>& pos_and_mom_array,                // array of positions and cell moments
                                          const std::vector < std::vector <int> >& index_atoms_array,  // 2D array of [cells][atomID]
                                          const std::vector<double>& atoms_coords_x,                   // input arrays of atom coordinates
                                          const std::vector<double>& atoms_coords_y,                   //
                                          const std::vector<double>& atoms_coords_z,                   //
                                          const std::vector<double>& atoms_moments,                    // input array of atom moments (Bohr magnetons)
                                          std::vector<int>& list_of_cells_with_atoms,                  // list of cells to access atoms
                                          std::vector< std::vector<double> >& atoms_in_cells_array     // output array of positions and moments of atoms in cells
                                         );
      void gather_atomistic_cell_data(const int num_cells,
                                      const int num_local_cells,
                                      const std::vector<int>& num_atoms_in_cell,                   // number of atoms in each cell (local CPU)
                                      const std::vector<int>& list_of_local_cells,                 // numerical list of cells containing atoms on local processor
                                      const std::vector<int>& global_atoms_in_cell_count,          // number of atoms in each cell (all CPUs)
                                      const std::vector < std::vector <int> >& index_atoms_array,  // 2D array of [cells][atomID]
                                      const std::vector<double>& atoms_coords_x,                   // input arrays of atom coordinates
                                      const std::vector<double>& atoms_coords_y,                   //
                                      const std::vector<double>& atoms_coords_z,                   //
                                      const std::vector<double>& atoms_moments,                    // input array of atom moments (Bohr magnetons)
                                      const std::vector<int>& list_of_cells_i_need,                // cells (with atoms) needed on this process, in increasing order
                                      std::vector<int>& list_of_cells_with_atoms,                  // output list of the cells in atoms_in_cells_array
                                      std::vector< std::vector<double> >& atoms_in_cells_array     // output array of positions and moments of atoms in cells
                                     );

      /*--------------------------------------------------------*/
      /*Function to send cells field to be output in cfg file   */
      /*--------------------------------------------------------*/
      int send_cells_demag_factor(std::vector<int>& cells_cell_id_array,
                                 std::vector<double>& N_tensor_array,
                                 int cells_num_local_cells);

      //-----------------------------------------------------------------
      // Function to initialise atomic resolution output of dipole field
      //-----------------------------------------------------------------
      void output_atomistic_coordinates(int num_atoms,                      // number of atoms (only correct in serial)
                                        std::vector<double>& x_coord_array, // atomic coordinates (angstroms)
                                        std::vector<double>& y_coord_array,
                                        std::vector<double>& z_coord_array,
                                        std::vector<double>& moments_array);

       //-----------------------------------------------------------------
       // Functions to output dipole fields
       //-----------------------------------------------------------------
       void output_atomistic_dipole_fields();

       //-----------------------------------------------------------------
       // Function to output solver memory information
       //-----------------------------------------------------------------
       void output_dipole_solver_mem_info(int num_cells, int num_local_cells);
       void check_tensor_solver_memory(int num_cells, int num_local_cells);

   } // end of internal namespace

} // end of dipole namespace

#endif //DIPOLE_INTERNAL_H_
