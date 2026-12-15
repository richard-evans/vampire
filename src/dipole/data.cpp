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

// Vampire headers
#include "dipole.hpp"

// dipole module headers
#include "internal.hpp"

namespace dipole{

   //------------------------------------------------------------------------------
   // Externally visible variables
   //------------------------------------------------------------------------------
   int update_rate=100; /// timesteps between updates
   int update_time=-1; /// last update time

   bool activated=false;
   bool full_cell_fields = true; // another module reads every cell's arrays or dipole field (set in initialize_modules)

   //std::ofstream field("dipole-field");

   // define arrays for B-field
   std::vector < double > cells_field_array_x;
   std::vector < double > cells_field_array_y;
   std::vector < double > cells_field_array_z;
   std::vector < double > atom_dipolar_field_array_x;
   std::vector < double > atom_dipolar_field_array_y;
   std::vector < double > atom_dipolar_field_array_z;

   // define arrays for mu_0*Hdemag - field
   std::vector < double > cells_mu0Hd_field_array_x;
   std::vector < double > cells_mu0Hd_field_array_y;
   std::vector < double > cells_mu0Hd_field_array_z;
   std::vector < double > atom_mu0demag_field_array_x;
   std::vector < double > atom_mu0demag_field_array_y;
   std::vector < double > atom_mu0demag_field_array_z;

   std::vector<int> atomistic_dd_neighbourlist;
   std::vector<int> atomistic_dd_neighbourlist_start;
   std::vector<int> atomistic_dd_neighbourlist_end;


   double cutoff = 3.0;  /// cutoff distance between cells over which bare macro cell model can be applied
                         /// N.B.: after 12 cells inter-intra method is equivalent to bare macrocell method.
                         /// 3 cells keeps the largest cell-averaged tensor error below 0.5 % of mu0 Ms
                         /// (1.6 % with 2 cells) for spheres, discs and rods, for about twice the set-up time.
   double atomistic_cutoff = 20.0; //distance in A;
   bool atomsitic_tensor_enabled = true;

   int cells_num_cells;
   int cells_num_local_cells;
   std::vector <double> cells_volume_array;

   namespace internal{

      std::vector < int > cell_dx;
      std::vector < int > cell_dy;
      std::vector < int > cell_dz;
      std::vector < std::vector < std::vector<int> > > idarray;

      //------------------------------------------------------------------------
      // Shared variables inside dipole module
      //------------------------------------------------------------------------
      bool initialised=false;
      bool output_atomistic_dipole_field = false; // flag to toggle output of atomic resolution dipole field
      bool output_dipole_field = false; // flag to toggle output of dipole field
      bool output_timings = false; // log the build and update times and memory use (DIPOLE_SCALING, MEMORY_CHECKPOINT)

      int update_time=-1; /// last update time
      bool update_rate_set = false; // dipole:field-update-rate given in the input file
      bool non_magnetic_sensors = false; // calculate the field at kept non-magnetic atoms (dipole:non-magnetic-sensors)

      // solver to be used for dipole method
      dipole::internal::solver_t solver = dipole::internal::tensor; // default is tensor method

      const double prefactor=1.0e+23; // 1e-7/1e30

      std::vector <std::vector < double > > rij_tensor_xx;
      std::vector <std::vector < double > > rij_tensor_xy;
      std::vector <std::vector < double > > rij_tensor_xz;

      std::vector <std::vector < double > > rij_tensor_yy;
      std::vector <std::vector < double > > rij_tensor_yz;
      std::vector <std::vector < double > > rij_tensor_zz;

      // tensor solver with dipole:on-the-fly-tensors: one tensor row, recomputed for each local cell at
      // every update from the atomistic cell data kept from initialisation (instead of a row per local cell)
      bool on_the_fly_tensors = false;
      double otf_cutoff = 0.0;
      std::vector<int> otf_global_atoms_in_cell_count;
      std::vector<double> otf_cells_pos_and_mom_array;
      std::vector<int> otf_list_of_cells_with_atoms;
      std::vector< std::vector<double> > otf_atoms_in_cells_array;

      int num_atoms;
      std::vector < int > atom_type_array;
      std::vector < int > atom_cell_id_array;

      std::vector <int>  cells_local_cell_array;
      std::vector <int>  cells_num_atoms_in_cell;

      std::vector<double> cells_pos_and_mom_array;
      std::vector < int > proc_cell_index_array1D;


      //------------------------------------------------------------------------
      // data structures for atomistic solver
      // (copy of all atom positions and spins on all processors)
      //------------------------------------------------------------------------

      int num_local_atoms = 0; // number of local atoms (my processor)
      int total_num_atoms = 0; // number of total atoms (all processors)

      // arrays to store atomic coordinates
      std::vector <double> cx(0);
      std::vector <double> cy(0);
      std::vector <double> cz(0);

      // arrays to store atomic spins
      std::vector <double> sx(0);
      std::vector <double> sy(0);
      std::vector <double> sz(0);
      std::vector <double> sm(0);

      // arrays for calculating displacements for parallelisation
      std::vector <int> receive_counts(0);
      std::vector <int> receive_displacements(0);

      //------------------------------------------------------------------------
      // Shared functions inside dipole module
      //------------------------------------------------------------------------
      void update_field();
      #ifdef FFT
         fftw_plan MxP,MyP,MzP;
         fftw_plan HxP,HyP,HzP;
         fftw_complex *N2xx0; //3D Array for dipolar field
         fftw_complex *N2xy0;
         fftw_complex *N2xz0;

         fftw_complex *N2yx0; //3D Array for dipolar field
         fftw_complex *N2yy0;
         fftw_complex *N2yz0;

         fftw_complex *N2zx0; //3D Array for dipolar field
         fftw_complex *N2zy0;
         fftw_complex *N2zz0;

         fftw_complex *N2xx; //3D Array for dipolar field
         fftw_complex *N2xy;
         fftw_complex *N2xz;

         fftw_complex *N2yx; //3D Array for dipolar field
         fftw_complex *N2yy;
         fftw_complex *N2yz;

         fftw_complex *N2zx; //3D Array for dipolar field
         fftw_complex *N2zy;
         fftw_complex *N2zz;


         fftw_complex *Mx_in; //3D Array for dipolar field
         fftw_complex *My_in;
         fftw_complex *Mz_in;

         fftw_complex *Hx_in; //3D Array for dipolar field
         fftw_complex *Hy_in;
         fftw_complex *Hz_in;

         fftw_complex *Mx_out; //3D Array for dipolar field
         fftw_complex *My_out;
         fftw_complex *Mz_out;

         fftw_complex *Hx_out; //3D Array for dipolar field
         fftw_complex *Hy_out;
         fftw_complex *Hz_out;

         //stores number of macrocells in x,y,z
         unsigned int num_macro_cells_x;
         unsigned int num_macro_cells_y;
         unsigned int num_macro_cells_z;
         unsigned int eight_num_cells;
      #endif
      void update_field_fft();

      //------------------------------------------------------------------------
      // Atomistic FFT solver
      //------------------------------------------------------------------------
      namespace atomistic_fft{

         #ifdef FFT

            bool initialised = false;

            int num_sites = 0;          // number of source sites (holding magnetic atoms)
            int num_sensor_sites = 0;   // number of sensor sites (holding only non-magnetic sensor atoms)
            int num_pairs = 0;          // number of source site pairs s <= t
            int Nx = 0, Ny = 0, Nz = 0; // grid size in unit cells (padded along open directions)
            int Nz_padded = 0;          // real space size of the last dimension, 2 (Nz/2+1)
            int64_t num_local_real = 0; // number of real space grid points (padded) on this process
            int64_t num_local_k = 0;    // number of wave vectors on this process

            double*       M_r = nullptr; // real space moments
            double*       H_r = nullptr; // real space field
            fftw_complex* M_k = nullptr; // k-space moments
            fftw_complex* H_k = nullptr; // k-space field
            fftw_complex* K_k = nullptr; // k-space source tensors
            fftw_complex* S_k = nullptr; // k-space sensor tensors

            fftw_plan plan_M; // forward transform of the moments
            fftw_plan plan_H; // inverse transform of the fields

            std::vector<int>    pair_index;  // index of the stored pair for sites s, t
            std::vector<double> atom_moment; // atomic moment (bohr magnetons)

            std::vector<int>     send_atoms;      // local atoms sent, ordered by the process holding them
            std::vector<int>     atom_send_index; // position of each local atom in send_atoms
            std::vector<int64_t> recv_m_offset;   // offset in M_r of each atom received
            std::vector<int64_t> recv_h_offset;   // offset in H_r of each atom received
            std::vector<double>  send_buffer;     // 3 values per atom sent
            std::vector<double>  recv_buffer;     // 3 values per atom received

            int count = 0;           // number of field updates
            double total_time = 0.0; // total time of the field updates (s)

         #endif

      } // end of atomistic_fft namespace

   } // end of internal namespace

} // end of dipole namespace
