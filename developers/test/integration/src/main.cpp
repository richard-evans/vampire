//------------------------------------------------------------------------------
//
//   This file is part of the VAMPIRE open source package under the
//   Free BSD licence (see licence file for details).
//
//   (c) Richard F L Evans 2022. All rights reserved.
//
//   Email: richard.evans@york.ac.uk
//
//------------------------------------------------------------------------------
//

// C++ standard library headers

// module headers
#include "internal.hpp"

//------------------------------------------------------------------------------
// Usage: ./integration_tests [--extended | --all] [--mpi N]
//
//   (no option)  run standard tests only (fast, run on every change)
//   --extended   run extended tests only (long running statistical tests)
//   --all        run standard and extended tests
//   --mpi N      run vampire-parallel on N processes instead of vampire-serial
//------------------------------------------------------------------------------
int main(int argc, char* argv[]){

   // determine which test sets to run
   bool standard = true;
   bool extended = false;
   int mpi_processes = 0; // 0 = serial
   for(int arg = 1; arg < argc; ++arg){
      const std::string option = argv[arg];
      if(option == "--extended"){ standard = false; extended = true; }
      else if(option == "--all"){ standard = true;  extended = true; }
      else if(option == "--mpi" && arg + 1 < argc && std::atoi(argv[arg+1]) > 0){
         mpi_processes = std::atoi(argv[arg+1]);
         ++arg;
      }
      else{
         std::cerr << "Unknown option " << option << std::endl;
         std::cerr << "Usage: " << argv[0] << " [--extended | --all] [--mpi N]" << std::endl;
         return 1;
      }
   }

   std::cout << "---------------------------------------------------------------------" << std::endl;
   std::cout << "    Running system test suite for vampire code";
   if(mpi_processes > 0) std::cout << " (mpi, np = " << mpi_processes << ")";
   std::cout << std::endl;
   std::cout << "---------------------------------------------------------------------" << std::endl;

   // Get vampire path and command
   //std::string path = std::filesystem::current_path();
   // the vampire root is the first directory above this one that contains hdr/
   std::filesystem::path root = std::filesystem::current_path();
   while(!std::filesystem::is_directory(root/"hdr") && root != root.parent_path()) root = root.parent_path();
   std::string path_string = root.string();

   // command to run vampire, and the same with its standard output discarded for the simulation tests
   std::string command = path_string+"/vampire-serial";
   if(mpi_processes > 0){
      command = "mpirun -np " + std::to_string(mpi_processes) + " " + path_string + "/vampire-parallel";
   }
   std::string exe = command + " 1>/dev/null";

   //std::cout << exe << std::endl;

   //return 0;

   //---------------------------------------------------------------------------
   // Run tests
   //---------------------------------------------------------------------------
   unsigned int fail = 0;
   unsigned int skipped = 0;

   // tests on a single spin cannot be decomposed over several mpi processes, so are skipped in mpi mode
   auto serial_only = [&](const std::string dir){
      if(mpi_processes == 0) return true;
      std::stringstream test_name;
      test_name << "Skipping " << dir;
      std::cout << std::setw(60) << std::left << test_name.str() << " : SKIPPED (serial only)" << std::endl;
      skipped += 1;
      return false;
   };

   //---------------------------------------------------------------------------
   // Standard tests
   //---------------------------------------------------------------------------
   if(standard){

      // version number and git commit of the build
      if( !version_test(command) ) fail += 1;

      // Exchange energy tests
      if( !energy_test("crystals/sc" , -3.0e-17, exe, "exchange" ) ) fail += 1;
      if( !energy_test("crystals/fcc", -2.4e-16, exe, "exchange" ) ) fail += 1;
      if( !energy_test("crystals/bcc", -8.0e-18, exe, "exchange" ) ) fail += 1;

      // Anisotropy energy tests
      if( !energy_test("anisotropy/uniaxial", -1.0e-20, exe, "anisotropy" ) ) fail += 1;

      // Neel pair anisotropy energy for a single periodic layer (every atom a surface atom with
      // neighbours at +-x and +-y): second order, and fourth order with spins along z and x
      if( !energy_test("anisotropy/neel-second-order",   -1.0e-19,           exe, "Neel" ) ) fail += 1;
      if( !energy_test("anisotropy/neel-fourth-order-z",  5.80952380952e-20, exe, "Neel" ) ) fail += 1;
      if( !energy_test("anisotropy/neel-fourth-order-x", -4.90476190476e-20, exe, "Neel" ) ) fail += 1;

      // Anisotropy energy tests for each anisotropy term: five non-interacting layers of
      // 100 atoms with spins along [001], [100], [111], d4 = (0.3,-0.5,0.8) and d5 = (-0.6,0.2,0.4)
      // (normalised); output:material-total-energy gives the energy of each layer
      // uniaxial-second-order: E = -K (S.e)^2, e = [111], for 100 spins along each direction
      if( !final_values_test("anisotropy/uniaxial-second-order", { {"E[001]", 0, -3.333333333333334e-22, 1.0e-10, 1.0e-30},
                                                                   {"E[100]", 1, -3.333333333333334e-22, 1.0e-10, 1.0e-30},
                                                                   {"E[111]", 2, -1.000000000000000e-21, 1.0e-10, 1.0e-30},
                                                                   {"E(d4)", 3, -1.224489795918368e-22, 1.0e-10, 1.0e-30},
                                                                   {"E(d5)", 4, 0.0, 1.0e-10, 1.0e-30} }, exe ) ) fail += 1;
      // uniaxial-fourth-order: E = -K [(S.e)^4 - 6/7 (S.e)^2], e = [111], for 100 spins along each direction
      if( !final_values_test("anisotropy/uniaxial-fourth-order", { {"E[001]", 0, 1.746031746031746e-22, 1.0e-10, 1.0e-30},
                                                                   {"E[100]", 1, 1.746031746031746e-22, 1.0e-10, 1.0e-30},
                                                                   {"E[111]", 2, -1.428571428571435e-22, 1.0e-10, 1.0e-30},
                                                                   {"E(d4)", 3, 8.996251561849234e-23, 1.0e-10, 1.0e-30},
                                                                   {"E(d5)", 4, 0.0, 1.0e-10, 1.0e-30} }, exe ) ) fail += 1;
      // uniaxial-sixth-order: E = -K [(S.e)^6 - 15/11 (S.e)^4 + 5/11 (S.e)^2], e = [111], for 100 spins along each direction
      if( !final_values_test("anisotropy/uniaxial-sixth-order", { {"E[001]", 0, -3.703703703703701e-23, 1.0e-10, 1.0e-30},
                                                                  {"E[100]", 1, -3.703703703703701e-23, 1.0e-10, 1.0e-30},
                                                                  {"E[111]", 2, -9.090909090909143e-23, 1.0e-10, 1.0e-30},
                                                                  {"E(d4)", 3, -3.704857051676831e-23, 1.0e-10, 1.0e-30},
                                                                  {"E(d5)", 4, 0.0, 1.0e-10, 1.0e-30} }, exe ) ) fail += 1;
      // cubic-fourth-order: E = -K/2 (Sx^4 + Sy^4 + Sz^4), for 100 spins along each direction
      if( !final_values_test("anisotropy/cubic-fourth-order", { {"E[001]", 0, -5.000000000000000e-22, 1.0e-10, 1.0e-30},
                                                                {"E[100]", 1, -5.000000000000000e-22, 1.0e-10, 1.0e-30},
                                                                {"E[111]", 2, -1.666666666666668e-22, 1.0e-10, 1.0e-30},
                                                                {"E(d4)", 3, -2.500000000000001e-22, 1.0e-10, 1.0e-30},
                                                                {"E(d5)", 4, -2.499999999999999e-22, 1.0e-10, 1.0e-30} }, exe ) ) fail += 1;
      // cubic-sixth-order: E = K Sx^2 Sy^2 Sz^2, for 100 spins along each direction
      if( !final_values_test("anisotropy/cubic-sixth-order", { {"E[001]", 0, 0.0, 1.0e-10, 1.0e-30},
                                                               {"E[100]", 1, 0.0, 1.0e-10, 1.0e-30},
                                                               {"E[111]", 2, 3.703703703703706e-23, 1.0e-10, 1.0e-30},
                                                               {"E(d4)", 3, 1.529974755416535e-23, 1.0e-10, 1.0e-30},
                                                               {"E(d5)", 4, 1.311953352769679e-23, 1.0e-10, 1.0e-30} }, exe ) ) fail += 1;
      // cubic-fourth-order-rotated: E = -K/2 sum_i (S.e_i)^4, e1 = [110], e2 = [-110], e3 = e1 x e2, for 100 spins along each direction
      if( !final_values_test("anisotropy/cubic-fourth-order-rotated", { {"E[001]", 0, -4.999999999999996e-22, 1.0e-10, 1.0e-30},
                                                                        {"E[100]", 1, -2.499999999999999e-22, 1.0e-10, 1.0e-30},
                                                                        {"E[111]", 2, -2.777777777777778e-22, 1.0e-10, 1.0e-30},
                                                                        {"E(d4)", 3, -2.667638483965012e-22, 1.0e-10, 1.0e-30},
                                                                        {"E(d5)", 4, -2.142857142857142e-22, 1.0e-10, 1.0e-30} }, exe ) ) fail += 1;
      // biaxial-fourth-order: E = -K/2 [(S.u1)^4 + (S.u2)^4], u1 = [110], u2 = [1-10], for 100 spins along each direction
      if( !final_values_test("anisotropy/biaxial-fourth-order", { {"E[001]", 0, 0.0, 1.0e-10, 1.0e-30},
                                                                  {"E[100]", 1, -2.499999999999999e-22, 1.0e-10, 1.0e-30},
                                                                  {"E[111]", 2, -2.222222222222222e-22, 1.0e-10, 1.0e-30},
                                                                  {"E(d4)", 3, -5.351936693044559e-23, 1.0e-10, 1.0e-30},
                                                                  {"E(d5)", 4, -1.734693877551020e-22, 1.0e-10, 1.0e-30} }, exe ) ) fail += 1;
      // triaxial-second-order: E = -(kx Sx^2 + ky Sy^2 + kz Sz^2), k = (1,2,-3) x 1e-23 J, for 100 spins along each direction
      if( !final_values_test("anisotropy/triaxial-second-order", { {"E[001]", 0, 3.000000000000000e-21, 1.0e-10, 1.0e-30},
                                                                   {"E[100]", 1, -9.999999999999999e-22, 1.0e-10, 1.0e-30},
                                                                   {"E[111]", 2, 0.0, 1.0e-10, 1.0e-30},
                                                                   {"E(d4)", 3, 1.357142857142857e-21, 1.0e-10, 1.0e-30},
                                                                   {"E(d5)", 4, 7.142857142857171e-23, 1.0e-10, 1.0e-30} }, exe ) ) fail += 1;
      // triaxial-fourth-order: E = -sum_i k_i (S_i^4 - 30/35 S_i^2), k = (1,2,-3) x 1e-23 J, for 100 spins along each direction
      if( !final_values_test("anisotropy/triaxial-fourth-order", { {"E[001]", 0, 4.285714285714287e-22, 1.0e-10, 1.0e-30},
                                                                   {"E[100]", 1, -1.428571428571429e-22, 1.0e-10, 1.0e-30},
                                                                   {"E[111]", 2, -3.673419846319648e-38, 1.0e-10, 1.0e-30},
                                                                   {"E(d4)", 3, -2.238650562265698e-23, 1.0e-10, 1.0e-30},
                                                                   {"E(d5)", 4, -2.397959183673470e-22, 1.0e-10, 1.0e-30} }, exe ) ) fail += 1;

      // DMI energy tests
      if( !energy_test("energy/dmi", -2.0e-18, exe, "dmi" ) ) fail += 1;

      // Exchange energy tests on a chain of alternating A and B spins (chain.ucf) along general
      // directions S_A = (0.3,-0.5,0.8) and S_B = (0.5,0.4,0.7) (normalised)
      // isotropic exchange: E = -N J (S_A.S_B), J = 1e-21 J, for N = 2000 spins
      if( !final_values_test("exchange/isotropic", { {"exchange energy", 0, -1.086090160499898e-18, 1.0e-10} }, exe ) ) fail += 1;
      // the same with normalised exchange (UCF J = 1 times material exchange-matrix = 1e-21 J), in both spellings
      if( !final_values_test("exchange/normalised-isotropic", { {"exchange energy", 0, -1.086090160499898e-18, 1.0e-10} }, exe ) ) fail += 1;
      if( !final_values_test("exchange/normalized-isotropic", { {"exchange energy", 0, -1.086090160499898e-18, 1.0e-10} }, exe ) ) fail += 1;
      // vectorial exchange: E = -N sum_k J_kk S_A,k S_B,k, J = (1,2,3) x 1e-21 J, for N = 2000 spins
      if( !final_values_test("exchange/vectorial", { {"exchange energy", 0, -3.045311626499714e-18, 1.0e-10} }, exe ) ) fail += 1;
      // tensorial exchange: E = -N S_A^T J S_B for a general 3x3 J (with J^T for B->A bonds), for N = 2000 spins
      if( !final_values_test("exchange/tensorial", { {"exchange energy", 0, -2.606616385199755e-18, 1.0e-10} }, exe ) ) fail += 1;
      // biquadratic exchange: E = -N Jbq (S_A.S_B)^2, Jbq = 1e-21 J, bilinear J = 0, for N = 2000 spins
      if( !final_values_test("exchange/biquadratic", { {"exchange energy", 0, -5.897959183673468e-19, 1.0e-10} }, exe ) ) fail += 1;
      // bond anisotropy: E = -N J (S_A.S_B) + N K S_A,x S_B,x for bonds along x, J = 1e-21 J, K = 0.5e-21 J,
      // for N = 2000 spins (nearest neighbour bonds only, all within the bond anisotropy cutoff)
      if( !final_values_test("exchange/bond-anisotropy", { {"exchange energy", 0, -9.263710192499127e-19, 1.0e-10} }, exe ) ) fail += 1;
      // the same chain with extra A-A and B-B bonds at 6 A (J = 0) beyond the 3.5 A bond anisotropy cutoff: they must add
      // no bond anisotropy, so the energy is unchanged (these bonds used to get the previous neighbour's tensor, -7.4156e-19 J)
      if( !final_values_test("exchange/bond-anisotropy-cutoff", { {"exchange energy", 0, -9.263710192499127e-19, 1.0e-10} }, exe ) ) fail += 1;
      // the same chain with exchange in absolute units in the unit cell file (J = 1e-21 J, no exchange-matrix): the
      // exchange must be kept with bond anisotropy enabled (it used to be multiplied by the unset exchange-matrix, giving zero)
      if( !final_values_test("exchange/bond-anisotropy-absolute", { {"exchange energy", 0, -9.263710192499127e-19, 1.0e-10} }, exe ) ) fail += 1;
      // and with K = 0 the energy must equal that without bond anisotropy, E = -N J (S_A.S_B)
      if( !final_values_test("exchange/bond-anisotropy-absolute-zero", { {"exchange energy", 0, -1.086090160499898e-18, 1.0e-10} }, exe ) ) fail += 1;
      // bond anisotropy acts only between magnetic atoms: with material B non-magnetic (kept) K = 0.5e-21 J must add nothing,
      // leaving the bilinear exchange of the A spins, E = -N/2 J (S_A.S_B)
      if( !final_values_test("exchange/bond-anisotropy-non-magnetic", { {"exchange energy", 0, -5.430450802499443e-19, 1.0e-10} }, exe ) ) fail += 1;
      // mediated Kitaev exchange: the chain with two non-magnetic ligands X per A-B bond at y = +/-0.75 A, so that the
      // Kitaev axis is the plaquette normal z, not the bond: E = -N J (S_A.S_B) + N K S_A,z S_B,z, K = 0.5e-21 J
      if( !final_values_test("exchange/kitaev", { {"exchange energy", 0, -4.898053664999537e-19, 1.0e-10} }, exe ) ) fail += 1;
      // one ligand per bond: each mediator contributes K/2, E = -N J (S_A.S_B) + N K/2 S_A,z S_B,z
      if( !final_values_test("exchange/kitaev-one-ligand", { {"exchange energy", 0, -7.879477634999256e-19, 1.0e-10} }, exe ) ) fail += 1;
      // ligands on the bond (180 degrees) define no Kitaev axis and are skipped, E = -N J (S_A.S_B)
      if( !final_values_test("exchange/kitaev-collinear", { {"exchange energy", 0, -1.0860901604998976e-18, 1.0e-10} }, exe ) ) fail += 1;
      // Kitaev and bond anisotropy add independently: E = -N J (S_A.S_B) + N K (S_A,x S_B,x + S_A,z S_B,z)
      if( !final_values_test("exchange/kitaev-plus-bond-anisotropy", { {"exchange energy", 0, -3.300862252499688e-19, 1.0e-10} }, exe ) ) fail += 1;
      // four-spin exchange, E_q = -(D/3)[(Si.Sj)(Sk.Sl) + (Si.Sk)(Sj.Sl) + (Si.Sl)(Sj.Sk)] per quartet
      // simple cubic, centre and three nearest neighbours at 90 degrees: 8 quartets per atom, uniform state
      // E = -8 N D, D = 2e-22 J, for N = 343 spins
      if( !final_values_test("exchange/four-spin", { {"exchange energy", 0, -5.488e-19, 1.0e-10} }, exe ) ) fail += 1;
      // rocksalt, sublattices A and B along general directions, every centre-leaf pair A-B:
      // E = -8 N D_AB (S_A.S_B), D_AB = 1e-22 J, for N = 512 spins (D_AA and D_BB must not enter)
      if( !final_values_test("exchange/four-spin-two-sublattice", { {"exchange energy", 0, -2.224312648703791e-19, 1.0e-10} }, exe ) ) fail += 1;
      // fcc with d1 = d2: regular nearest neighbour tetrahedra, 2 per atom, each counted once:
      // uniform state E = -2 N D, D = 2e-22 J, for N = 500 spins
      if( !final_values_test("exchange/four-spin-tetrahedral", { {"exchange energy", 0, -2.0e-19, 1.0e-10} }, exe ) ) fail += 1;

      // Integrator tests
      if( serial_only("dynamics/heun") && !integrator_test("dynamics/heun",    9.74e-11, -0.103927, -0.338608, 0.935171, exe ) ) fail += 1;
      if( serial_only("dynamics/midpoint") && !integrator_test("dynamics/midpoint",9.74e-11, -0.103927, -0.338608, 0.935171, exe ) ) fail += 1;
      if( serial_only("dynamics/rkmk2") && !integrator_test("dynamics/rkmk2",   9.74e-11, -0.103927, -0.338608, 0.935171, exe ) ) fail += 1;
      if( serial_only("dynamics/rkmk4") && !integrator_test("dynamics/rkmk4",   9.74e-11, -0.103927, -0.338608, 0.935171, exe ) ) fail += 1;
      if( serial_only("dynamics/dm") && !integrator_test("dynamics/dm",      9.74e-11, -0.103927, -0.338608, 0.935171, exe ) ) fail += 1;

      // Integrator convergence order: error at t = 20 ps for dt = 100 fs and 50 fs vs the exact damped precession
      if( serial_only("dynamics/convergence-llg-heun") && !convergence_test("dynamics/convergence-llg-heun", 0.1, 1.0, 2.0, 0.15, exe ) ) fail += 1;
      if( serial_only("dynamics/convergence-llg-midpoint") && !convergence_test("dynamics/convergence-llg-midpoint", 0.1, 1.0, 2.0, 0.15, exe ) ) fail += 1;
      if( serial_only("dynamics/convergence-llg-dm") && !convergence_test("dynamics/convergence-llg-dm", 0.1, 1.0, 2.0, 0.15, exe ) ) fail += 1;
      if( serial_only("dynamics/convergence-llg-rkmk2") && !convergence_test("dynamics/convergence-llg-rkmk2", 0.1, 1.0, 2.0, 0.15, exe ) ) fail += 1;
      if( serial_only("dynamics/convergence-llg-rkmk4") && !convergence_test("dynamics/convergence-llg-rkmk4", 0.1, 1.0, 4.0, 0.15, exe ) ) fail += 1;

      // Program tests
      // effective-damping: single spin rotated 120 degrees from z relaxing in 1T field along z
      if( serial_only("dynamics/effective-damping") && !integrator_test("dynamics/effective-damping", 9.75e-11, -0.552854, 0.159192, 0.817931, exe ) ) fail += 1;

      // Structure tests
      if( !material_atoms_test("structure/core-shell", 3474, 485, 0, 0, exe ) ) fail += 1;
      if( !material_atoms_test("structure/multilayer", 1000, 1000, 0, 0, exe ) ) fail += 1;

      // Domain wall program: a wall relaxed at T = 0 in a chain (a = 10 A, J = 1e-21 J, ku = 1e-23 J) has the
      // tanh profile with delta = a sqrt(J/(2 ku)) = 70.71 A (measured 2026-12-08: 70.7 A) and, by default, a
      // Neel rotation through +x. The program used to build a collinear step that never relaxed.
      if( !domain_wall_test("program/domain-wall", "dw-200000.txt", 10.0, 70.71, 0.01, 1.0, exe ) ) fail += 1;

      // Dipole solver test: tensor and hierarchical fields against the atomistic solver for a 10 nm
      // diameter, two atom thick cylinder. Measured rms differences (2026-10-21): atoms 0.0864 (each
      // atom takes its cell field), cells 0.0077, hierarchical-tensor 3e-16 (the cylinder lies within
      // the hierarchical level 0 interaction range; see dipole/disc in the extended tests for the far
      // field); relative energy error 4.7e-11 (atomistic), 0.0035 (tensor and hierarchical)
      if( !dipole_solver_test("dipole/cylinder", 0.1, 0.01, 1.0e-10, 0.01, exe ) ) fail += 1;
      // the same cylinder in a non-magnetic fill (kept atoms), which must not change the fields of the
      // magnetic atoms (fill atoms used to enlarge the atomic volume of the self term, Nxx+Nyy+Nzz = 1.3)
      if( !dipole_solver_test("dipole/cylinder-fill", 0.1, 0.01, 1.0e-10, 0.01, exe ) ) fail += 1;
      // atomistic FFT solver against the atomistic solver for an hcp bilayer with random spins: equal to
      // round-off (measured 2026-12-03: 1.1e-15 for 2016 atoms, energies equal), or in a build without FFTW
      // refused with a message
      if( !dipole_fft_test("dipole/fft", "atomistic", "atomistic-fft", 1.0e-10, exe ) ) fail += 1;
      // macrocell FFT solver against the tensor solver for a cube of 4 x 4 x 4 cells, each of 4 x 4 x 4 atoms, so
      // that the cell centres of mass lie on the regular cell grid (where the two are the same model: exact tensors
      // within the cutoff, point dipoles beyond), with a domain wall: equal to round-off (measured 2026-12-08:
      // 1.2e-15, energies equal), or in a build without FFTW refused with a message
      if( !dipole_fft_test("dipole/fft-macrocell", "tensor", "fft", 1.0e-10, exe ) ) fail += 1;
      // macrocell FFT solver with periodic boundaries along x and y (even numbers of cells, so pairs at half the
      // period take the mean of the two images) against an independent calculation of the same model from the spins
      // written with 6 figures (measured 2026-12-08: 8.7e-8; an extra empty cell in the period gave 0.27, one-sided half
      // period images 0.063)
      if( !dipole_fft_reference_test("dipole/fft-periodic", 1.0e-5, exe ) ) fail += 1;

      // Monte Carlo equilibration test
      if( !final_value_test("montecarlo/equilibrium", 1.0, 1.0e-4, exe ) ) fail += 1;

      // Detailed balance of constrained Monte Carlo: at 1100 K (T/T_C = 0.91) the constrained magnetisation
      // length of a 10^3 sc ferromagnet must equal the plain Monte Carlo value, m = 0.506 +/- 0.002 (six
      // seeds, 2026-11-29). Fixed CMC and hybrid CMC give 0.502-0.511 over four seeds; leaving out the
      // Jacobian of downhill pair moves (25f39a68 to 5280c895) gave 0.614. CMC is serial only.
      if( serial_only("montecarlo/cmc-detailed-balance") &&
          !final_values_test("montecarlo/cmc-detailed-balance", { {"magnetisation", 1, 0.506, 4.0e-2} }, exe ) ) fail += 1;
      if( serial_only("montecarlo/hybrid-cmc-detailed-balance") &&
          !final_values_test("montecarlo/hybrid-cmc-detailed-balance", { {"magnetisation", 1, 0.506, 4.0e-2} }, exe ) ) fail += 1;

      // Checkpoint tests: a run saved part way and continued must match an uninterrupted run exactly
      if( !checkpoint_test("checkpoint/llg-heun", exe ) ) fail += 1;
      if( !checkpoint_test("checkpoint/monte-carlo", exe ) ) fail += 1;
      if( !checkpoint_test("checkpoint/monte-carlo-adaptive", exe ) ) fail += 1; // trial width of the adaptive move saved
      if( !checkpoint_test("checkpoint/llg-heun-xoshiro", exe ) ) fail += 1;
      if( !checkpoint_test("checkpoint/monte-carlo-xoshiro", exe ) ) fail += 1;
      if( !checkpoint_test("checkpoint/llg-heun-philox", exe ) ) fail += 1;
      if( !checkpoint_test("checkpoint/monte-carlo-philox", exe ) ) fail += 1;

      // Constants tests
      // gamma_SI: single spin precession — spin trajectory at t=9.74e-11 s with alpha=0.001
      if( serial_only("constants/gamma") && !integrator_test("constants/gamma", 9.74e-11, -0.127636, -0.991673, 0.0171491, exe ) ) fail += 1;
      // muB: Zeeman energy for 125 spins of 1 muB in 1T field = -125*muB = -1.15925125979e-21 J
      if( !energy_test("constants/muB", -1.15925125979e-21, exe, "muB" ) ) fail += 1;

      // Zeeman energy: E = -mu_s B (S.h), mu_s = 2 muB, B = 1.5 T, h = (1,2,2)/3, for 100 spins along
      // [001], [100], [111], d4 = (0.3,-0.5,0.8) and d5 = (-0.6,0.2,0.4) (normalised)
      if( !final_values_test("energy/zeeman", { {"E[001]", 0, -1.854802015660000e-21, 1.0e-10, 1.0e-30},
                                                {"E[100]", 1, -9.274010078300000e-22, 1.0e-10, 1.0e-30},
                                                {"E[111]", 2, -2.677176107586904e-21, 1.0e-10, 1.0e-30},
                                                {"E(d4)", 3, -8.431348390917834e-22, 1.0e-10, 1.0e-30},
                                                {"E(d5)", 4, -7.435750353104395e-22, 1.0e-10, 1.0e-30} }, exe ) ) fail += 1;
      // the same field set per material (material[i]:applied-field-strength/-unit-vector) instead of globally:
      // the material specific applied field energy must be included in the output energies
      if( !final_values_test("energy/zeeman-local", { {"E[001]", 0, -1.854802015660000e-21, 1.0e-10, 1.0e-30},
                                                      {"E[100]", 1, -9.274010078300000e-22, 1.0e-10, 1.0e-30},
                                                      {"E[111]", 2, -2.677176107586904e-21, 1.0e-10, 1.0e-30},
                                                      {"E(d4)", 3, -8.431348390917834e-22, 1.0e-10, 1.0e-30},
                                                      {"E(d5)", 4, -7.435750353104395e-22, 1.0e-10, 1.0e-30} }, exe ) ) fail += 1;
      // kB: single spin MC with fixed seed; final spin direction is deterministic and depends on kB
      if( serial_only("constants/kB") && !integrator_test("constants/kB", 9.74e-11, 0.411154, -0.829297, 0.378442, exe ) ) fail += 1;

   }

   //---------------------------------------------------------------------------
   // Extended tests
   //
   // Long running tests (several seconds or more each), typically comparing
   // thermal averages against exact results, with tolerances set by the
   // statistical noise.
   //---------------------------------------------------------------------------
   if(extended){

      // Statistics tests
      // non-interacting spins (mu_s = 2 muB, B = 1 T along z, T = 1 K) with exact Langevin results
      // where x = mu_s B / kB T = 1.343428 and L(x) = coth(x) - 1/x:
      //    specific heat (kB per spin)        C/kB  = 1 - x^2/sinh^2(x)                 = 0.433945
      //    transverse susceptibility (1/T)    chi_x = chi_y = (mu_s/kB T) L(x)/x          = 0.401776
      //    longitudinal susceptibility (1/T)  chi_z = (mu_s/kB T) (1/x^2 - 1/sinh^2(x))  = 0.323013
      if( !final_values_test("statistics/paramagnet", { {"specific heat",    0, 0.433945, 5.0e-2},
                                                        {"susceptibility x", 1, 0.401776, 5.0e-2},
                                                        {"susceptibility y", 2, 0.401776, 5.0e-2},
                                                        {"susceptibility z", 3, 0.323013, 5.0e-2} }, exe ) ) fail += 1;

      // Dipole solver test as for dipole/cylinder, for a 50 nm diameter disc (47698 atoms, about 5 s
      // for the three solvers) large enough for hierarchical levels 1-3 to contribute (the level L range
      // is 6 nm x 2^L). Measured (2026-10-28, coarse level tensors included): rms difference from
      // atomistic, atoms 0.0404 (tensor), 0.0404 (hierarchical); cells 0.0117, 0.0117;
      // hierarchical-tensor cells 4.3e-5; relative energy error 1.2e-10 (atomistic), 0.0054 (tensor),
      // 0.0054 (hierarchical)
      if( !dipole_solver_test("dipole/disc", 0.045, 0.015, 1.0e-4, 0.007, exe ) ) fail += 1;

   }

   // Summary
   std::cout << "---------------------------------------------------------------------" << std::endl;
   if(fail >0){
      std::cout << "Failed " << fail << " tests";
      if(skipped > 0) std::cout << ", skipped " << skipped;
      std::cout << " : OVERALL FAIL" << std::endl;
   }
   else{
      std::cout << "Failed " << fail << " tests";
      if(skipped > 0) std::cout << ", skipped " << skipped;
      std::cout << " : OVERALL PASS" << std::endl;
   }
   std::cout << "---------------------------------------------------------------------" << std::endl;

   return fail > 0 ? 1 : 0;

}
