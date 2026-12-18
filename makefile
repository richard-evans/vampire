#===================================================================
#
#								Makefile for VAMPIRE
#
#===================================================================

#----------------------------------------------------------------------
# Optional libraries
#----------------------------------------------------------------------
# Defaults are no extras (for easy compilation)
LIBS=
FFTW=
FFTW_MPI=

# Uncomment these to add FFTW for spin waves, FFT dipole and pre-generated quantum noise. Parallel builds with FFTW
# also need FFTW_MPI (FFTW built with MPI, e.g. MacPorts fftw-3 +openmpi), as the parallel atomistic FFT dipole solver
# uses FFTW-MPI: without it the parallel link fails with undefined fftw_mpi_* symbols. Serial builds ignore FFTW_MPI.
#LIBS= -lm -lfftw3 -L/opt/local/lib/
#FFTW= -DFFT -I/opt/local/include/
#FFTW_MPI= -lfftw3_mpi

# Add the CUDA libraries
CUDALIBS=-L/usr/local/cuda/lib64/ -lcuda -lcudart

#----------------------------------------------------------------------
# Compilers
#----------------------------------------------------------------------

# C++ standard for every build (serial, MPI, debug and CUDA)
CXXSTD=-std=c++17

# Header dependencies: each compile writes obj/<module>/<file>_<build>.d listing the headers it
# includes (-MMD), with an empty rule per header (-MP) so removed headers do not break the build.
# Included at the end of this file, so a changed header rebuilds the objects that use it. Not used by the IBM and
# nvcc (.cu) rules.
DEPFLAGS=-MMD -MP

# Specify compiler for MPI compilation with openmpi
export OMPI_CXX=g++
#export OMPI_CXX=icpx
#export OMPI_CXX=pathCC

# Specify compiler for MPI compilation with mpich
#export MPICH_CXX=g++
#export MPICH_CXX=bgxlc++

ICC=icpx $(CXXSTD) -DCOMP='"Intel C++ Compiler"'
GCC=g++ $(CXXSTD) -DCOMP='"GNU C++ Compiler"'
LLVM=clang++ $(CXXSTD) -DCOMP='"LLVM C++ Compiler"'
PCC=pathCC -DCOMP='"Pathscale C++ Compiler"'
IBM=bgxlc++ -DCOMP='"IBM XLC++ Compiler"'
MPICC=mpicxx $(CXXSTD) -DMPICF
MPIICC=mpiicpx $(CXXSTD) -DMPICF

export LANG=C
export LC_ALL=C

# Debug Flags
ICC_DBCFLAGS= -O0 -g -I./hdr
ICC_DBLFLAGS= -g -I./hdr

GCC_DBCFLAGS= -g -pg -fprofile-arcs -ftest-coverage -Wall -Wextra -O0 -fbounds-check -pedantic -Wno-long-long -I./hdr $(FFTW) -Wsign-compare
GCC_DBLFLAGS= -g -pg -fprofile-arcs -ftest-coverage -lstdc++ -fbounds-check -I./hdr $(FFTW) -Wsign-compare

PCC_DBCFLAGS= -O0 -I./hdr
PCC_DBLFLAGS= -O0 -I./hdr

IBM_DBCFLAGS= -O0 -Wall -pedantic -Wextra -I./hdr
IBM_DBLFLAGS= -O0 -Wall -pedantic -Wextra -I./hdr

LLVM_DBCFLAGS= -Wall -Wextra -O0 -pedantic -Wno-long-long -I./hdr $(FFTW) -Wsign-compare
LLVM_DBLFLAGS= -Wall -Wextra -O0 -lstdc++ -I./hdr $(FFTW) -Wsign-compare

# Performance Flags
# Intel oneAPI icpx (the classic icc/icpc have been removed). icpx defaults to -fp-model=fast, which allows
# value-changing optimisations, so ask for precise floating point as with the other compilers.
ICC_CFLAGS= -O3 -axCORE-AVX2 -fp-model=precise -I./hdr $(FFTW)
ICC_LDFLAGS= -I./hdr -axCORE-AVX2 $(FFTW)

# -fno-math-errno: sqrt and other maths functions need not set errno (vampire never reads it), which lets
# loops containing them vectorise; it does not change any result. Default on macOS clang, not on Linux.
LLVM_CFLAGS= -Wall -pedantic -O3 -mtune=native -funroll-loops -fno-math-errno -I./hdr $(FFTW)
LLVM_LDFLAGS= -I./hdr $(FFTW)

# Instruction set for the GCC builds (serial, parallel, parallel-archer): by default the build machine's own
# (vector width, FMA). If the build machine differs from the one that runs vampire (e.g. a cluster login
# node and its compute nodes), set it explicitly, e.g. make parallel GCC_ARCH=-march=znver3, or
# GCC_ARCH= for baseline x86-64. The test builds (serial-test, parallel-test) never use it.
GCC_ARCH?=-march=native
GCC_CFLAGS=-O3 -mtune=native $(GCC_ARCH) -funroll-all-loops -fexpensive-optimizations -funroll-loops -fno-math-errno -I./hdr $(FFTW) -Wsign-compare
GCC_LDFLAGS= -lstdc++ -I./hdr $(FFTW) -Wsign-compare

PCC_CFLAGS=-O2 -march=barcelona -ipa -I./hdr
PCC_LDFLAGS= -I./hdr -O2 -march=barcelona -ipa

IBM_CFLAGS=-O5 -qarch=450 -qtune=450 -I./hdr
IBM_LDFLAGS= -lstdc++ -I./hdr -O5 -qarch=450 -qtune=450

# Test suite builds (make serial-test, parallel-test): portable, bit for bit reproducible results on every platform.
# Fused multiply-add contraction (the default of clang on arm64, and of gcc whenever the target has FMA instructions)
# rounds a*b+c once instead of twice, which changes the last bit of results and grows into different trajectories in
# thermal and chaotic cases, so it is turned off. No architecture-specific flags, no fast-math. The regression goldens
# and validation references are made with these builds; optimised production builds may differ from them.
# FFTW_ESTIMATE_PLANS makes the atomistic FFT dipole solver plan its transforms with FFTW_ESTIMATE, which always
# picks the same algorithm (FFTW_MEASURE picks the fastest by timing, so results vary in the last bits run to run).
TEST_CXX=c++
TEST=$(TEST_CXX) $(CXXSTD) -DCOMP='"C++ compiler (test build)"'
TEST_CFLAGS= -O3 -ffp-contract=off -DFFTW_ESTIMATE_PLANS -I./hdr $(FFTW)
TEST_LDFLAGS= -I./hdr $(FFTW)

CRAY_CFLAGS= -O3 -hfp3 -I./hdr
CRAY_LDFLAGS= -I./hdr

CCC_CFLAGS=-I./hdr -O0
CCC_LDFLAGS=-I./hdr -O0


# Git commit recorded in the executable (log, output header, --version). Give it with make GHASH=<commit> for a
# build from a copy without .git (eg git archive); otherwise it is HEAD of the repository holding this makefile,
# with -dirty appended if tracked files differ from HEAD, or unknown outside a repository.
ifeq ($(origin GHASH),undefined)
   ifeq ($(realpath $(shell git rev-parse --show-toplevel 2>/dev/null)),$(realpath $(CURDIR)))
      GHASH:=$(shell git rev-parse HEAD)$(shell git diff --quiet HEAD -- 2>/dev/null || echo -dirty)
   else
      GHASH:=unknown
   endif
endif
# The githash objects depend on this file, rewritten only when the hash changes, so they are rebuilt after a commit
GHASH_FILE=obj/main/githash.txt
$(shell mkdir -p obj/main; echo '$(GHASH)' | cmp -s - $(GHASH_FILE) || echo '$(GHASH)' > $(GHASH_FILE))
# special options for certain files

OPTIONS=

# Objects (each module makefile appends its own)
OBJECTS=

# Include supplementary makefiles
include src/anisotropy/makefile
include src/atoms/makefile
include src/cells/makefile
include src/config/makefile
include src/constants/makefile
include src/create/makefile
include src/dipole/makefile
include src/environment/makefile
include src/exchange/makefile
include src/gpu/makefile
include src/grains/makefile
include src/hamr/makefile
include src/hierarchical/makefile
include src/integrate/makefile
include src/ltmp/makefile
include src/main/makefile
include src/material/makefile
include src/montecarlo/makefile
include src/micromagnetic/makefile
include src/mpi/makefile
include src/neighbours/makefile
include src/random/makefile
include src/program/makefile
include src/quantum/makefile
include src/simulate/makefile
include src/spininitialize/makefile
include src/spinlattice/makefile
include src/spintorque/makefile
include src/spintransport/makefile
include src/spinwaves/makefile
include src/statistics/makefile
include src/unitcell/makefile
include src/utility/makefile
include src/vio/makefile

# Cuda must be last for some odd reason
include src/cuda/makefile
include src/mgpu/makefile

ICC_OBJECTS=$(OBJECTS:.o=_i.o)
LLVM_OBJECTS=$(OBJECTS:.o=_llvm.o)
IBM_OBJECTS=$(OBJECTS:.o=_ibm.o)
ICCDB_OBJECTS=$(OBJECTS:.o=_idb.o)
GCCDB_OBJECTS=$(OBJECTS:.o=_gdb.o)
PCCDB_OBJECTS=$(OBJECTS:.o=_pdb.o)
IBMDB_OBJECTS=$(OBJECTS:.o=_ibmdb.o)
LLVMDB_OBJECTS=$(OBJECTS:.o=_llvmdb.o)
TEST_OBJECTS=$(OBJECTS:.o=_test.o)

MPI_OBJECTS=$(OBJECTS:.o=_par.o)
MPI_ICC_OBJECTS=$(OBJECTS:.o=_i_par.o)
MPI_LLVM_OBJECTS=$(OBJECTS:.o=_llvm_par.o)
MPI_TEST_OBJECTS=$(OBJECTS:.o=_test_par.o)
MPI_PCC_OBJECTS=$(OBJECTS:.o=_p_par.o)
MPI_IBM_OBJECTS=$(OBJECTS:.o=_ibm_par.o)
MPI_CRAY_OBJECTS=$(OBJECTS:.o=_cray_par.o)
MPI_ICCDB_OBJECTS=$(OBJECTS:.o=_idb_par.o)
MPI_GCCDB_OBJECTS=$(OBJECTS:.o=_gdb_par.o)
MPI_PCCDB_OBJECTS=$(OBJECTS:.o=_pdb_par.o)
MPI_IBMDB_OBJECTS=$(OBJECTS:.o=_ibmdb_par.o)
MPI_CRAYDB_OBJECTS=$(OBJECTS:.o=_craydb_par.o)
MPI_ARCHER_OBJECTS=$(OBJECTS:.o=_archer_par.o)

CUDAEXECUTABLE=vampire-cuda
EXECUTABLE=vampire-serial
PEXECUTABLE=vampire-parallel

# Set default make target in GNU make > v3.81
.DEFAULT_GOAL := all

# make serial and parallel versions and utilities
all: serial parallel vdc

#-------------------------------------------------------------------------------
# Serial Targets
#-------------------------------------------------------------------------------

# serial - use for linux systems (default)
serial: $(OBJECTS)
	$(GCC) $(GCC_LDFLAGS)  $(OBJECTS) $(LIBS) -o $(EXECUTABLE)

$(OBJECTS): obj/%.o: src/%.cpp
	$(GCC) -c $(DEPFLAGS) -o $@ $(GCC_CFLAGS) $(OPTIONS) $<

# serial - use for linux systems with the intel compiler
serial-intel: $(ICC_OBJECTS)
	$(ICC) $(ICC_LDFLAGS) $(LIBS) $(ICC_OBJECTS) -o $(EXECUTABLE)-intel

$(ICC_OBJECTS): obj/%_i.o: src/%.cpp
	$(ICC) -c $(DEPFLAGS) -o $@ $(ICC_CFLAGS) $(OPTIONS) $<

# serial - reproducible build for the test suites (developers/tests.sh)
serial-test: $(TEST_OBJECTS)
	$(TEST) $(TEST_LDFLAGS) $(TEST_OBJECTS) $(LIBS) -o $(EXECUTABLE)-test

$(TEST_OBJECTS): obj/%_test.o: src/%.cpp
	$(TEST) -c $(DEPFLAGS) -o $@ $(TEST_CFLAGS) $(OPTIONS) $<

# serial - use for macOS systems
serial-llvm: $(LLVM_OBJECTS)
	$(LLVM) $(LLVM_LDFLAGS) $(LIBS) $(LLVM_OBJECTS) -o $(EXECUTABLE)

$(LLVM_OBJECTS): obj/%_llvm.o: src/%.cpp
	$(LLVM) -c $(DEPFLAGS) -o $@ $(LLVM_CFLAGS) $(OPTIONS) $<

serial-ibm: $(IBM_OBJECTS)
	$(IBM) $(IBM_LDFLAGS) $(IBM_OBJECTS) -o $(EXECUTABLE)

$(IBM_OBJECTS): obj/%_ibm.o: src/%.cpp
	$(IBM) -c -o $@ $(IBM_CFLAGS) $(OPTIONS) $<

serial-debug: $(GCCDB_OBJECTS)
	$(GCC) $(GCC_DBLFLAGS) $(LIBS) $(GCCDB_OBJECTS) -o $(EXECUTABLE)-debug

$(GCCDB_OBJECTS): obj/%_gdb.o: src/%.cpp
	$(GCC) -c $(DEPFLAGS) -o $@ $(GCC_DBCFLAGS) $(OPTIONS) $<

serial-llvm-debug: $(LLVMDB_OBJECTS)
	$(LLVM) $(LLVM_DBLFLAGS) $(LIBS) $(LLVMDB_OBJECTS) -o $(EXECUTABLE)

$(LLVMDB_OBJECTS): obj/%_llvmdb.o: src/%.cpp
	$(LLVM) -c $(DEPFLAGS) -o $@ $(LLVM_DBCFLAGS) $(OPTIONS) $<

intel-debug: $(ICCDB_OBJECTS)
	$(ICC) $(ICC_DBLFLAGS) $(LIBS) $(ICCDB_OBJECTS) -o $(EXECUTABLE)-intel-debug

$(ICCDB_OBJECTS): obj/%_idb.o: src/%.cpp
	$(ICC) -c $(DEPFLAGS) -o $@ $(ICC_DBCFLAGS) $(OPTIONS) $<

pathscale-debug: $(ICCDB_OBJECTS)
	$(PCC) $(PCC_DBLFLAGS) $(LIBS) $(PCCDB_OBJECTS) -o $(EXECUTABLE)

$(PCCDB_OBJECTS): obj/%_pdb.o: src/%.cpp
	$(PCC) -c $(DEPFLAGS) -o $@ $(PCC_DBCFLAGS) $(OPTIONS) $<

#ibm-debug: $(ICCDB_OBJECTS)
#        $(PCC) $(PCC_DBLFLAGS) $(PCCDB_OBJECTS) -o $(EXECUTABLE)

#$(IBMDB_OBJECTS): obj/%_pdb.o: src/%.cpp
#	$(PCC) -c -o $@ $(PCC_DBCFLAGS) $<

#-------------------------------------------------------------------------------
# MPI Targets
#-------------------------------------------------------------------------------

# parallel - use for linux systems (default)
parallel: $(MPI_OBJECTS)
	$(MPICC) $(GCC_LDFLAGS) $(MPI_OBJECTS) $(FFTW_MPI) $(LIBS) -o $(PEXECUTABLE)

$(MPI_OBJECTS): obj/%_par.o: src/%.cpp
	$(MPICC) -c $(DEPFLAGS) -o $@ $(GCC_CFLAGS) $(OPTIONS) $<

parallel-intel: $(MPI_ICC_OBJECTS)
	$(MPIICC) $(ICC_LDFLAGS) $(FFTW_MPI) $(LIBS) $(MPI_ICC_OBJECTS) -o $(PEXECUTABLE)-intel

$(MPI_ICC_OBJECTS): obj/%_i_par.o: src/%.cpp
	$(MPIICC) -c $(DEPFLAGS) -o $@ $(ICC_CFLAGS) $(OPTIONS) $<

parallel-cray: $(MPI_CRAY_OBJECTS)
	$(MPICC) $(CRAY_LDFLAGS) $(FFTW_MPI) $(LIBS) $(MPI_CRAY_OBJECTS) -o $(PEXECUTABLE)

$(MPI_CRAY_OBJECTS): obj/%_cray_par.o: src/%.cpp
	$(MPICC) -c $(DEPFLAGS) -o $@ $(CRAY_CFLAGS) $<

parallel-archer: $(MPI_ARCHER_OBJECTS)
	CC -DMPICF $(GCC_LDFLAGS) $(FFTW_MPI) $(LIBS) $(MPI_ARCHER_OBJECTS) -o $(PEXECUTABLE)

$(MPI_ARCHER_OBJECTS): obj/%_archer_par.o: src/%.cpp
	CC -DMPICF -c $(DEPFLAGS) -o $@ $(GCC_CFLAGS) $(OPTIONS) $<

# parallel - reproducible build for the test suites (developers/tests.sh)
parallel-test: $(MPI_TEST_OBJECTS)
	$(MPICC) $(TEST_LDFLAGS) $(MPI_TEST_OBJECTS) $(FFTW_MPI) $(LIBS) -o $(PEXECUTABLE)-test

$(MPI_TEST_OBJECTS): obj/%_test_par.o: src/%.cpp
	$(MPICC) -c $(DEPFLAGS) -o $@ $(TEST_CFLAGS) $(OPTIONS) $<

# parallel - use for macOS systems
parallel-llvm: $(MPI_LLVM_OBJECTS)
	$(MPICC) $(LLVM_LDFLAGS) $(FFTW_MPI) $(LIBS) $(MPI_LLVM_OBJECTS) -o $(PEXECUTABLE)

$(MPI_LLVM_OBJECTS): obj/%_llvm_par.o: src/%.cpp
	$(MPICC) -c $(DEPFLAGS) -o $@ $(LLVM_CFLAGS) $(OPTIONS) $<

parallel-pathscale: $(MPI_PCC_OBJECTS)
	$(MPICC) $(PCC_LDFLAGS) $(FFTW_MPI) $(LIBS) $(MPI_PCC_OBJECTS) -o $(PEXECUTABLE)

$(MPI_PCC_OBJECTS): obj/%_p_par.o: src/%.cpp
	$(MPICC) -c $(DEPFLAGS) -o $@ $(PCC_CFLAGS) $(OPTIONS) $<

parallel-ibm: $(MPI_IBM_OBJECTS)
	$(MPICC) $(IBM_LDFLAGS) $(MPI_IBM_OBJECTS) -o $(PEXECUTABLE)

$(MPI_IBM_OBJECTS): obj/%_ibm_par.o: src/%.cpp
	$(MPICC) -c -o $@ $(IBM_CFLAGS) $(OPTIONS) $<

parallel-debug: $(MPI_GCCDB_OBJECTS)
	$(MPICC) $(GCC_DBLFLAGS) $(FFTW_MPI) $(LIBS) $(MPI_GCCDB_OBJECTS) -o $(PEXECUTABLE)-debug

$(MPI_GCCDB_OBJECTS): obj/%_gdb_par.o: src/%.cpp
	$(MPICC) -c $(DEPFLAGS) -o $@ $(GCC_DBCFLAGS) $(OPTIONS) $<

parallel-intel-debug: $(MPI_ICCDB_OBJECTS)
	$(MPIICC) $(ICC_DBLFLAGS) $(FFTW_MPI) $(LIBS) $(MPI_ICCDB_OBJECTS) -o $(PEXECUTABLE)-intel-debug

$(MPI_ICCDB_OBJECTS): obj/%_idb_par.o: src/%.cpp
	$(MPIICC) -c $(DEPFLAGS) -o $@ $(ICC_DBCFLAGS) $(OPTIONS) $<

parallel-cray-debug: $(MPI_CRAY_OBJECTS)
	$(MPICC) $(CCC_LDFLAGS) $(FFTW_MPI) $(LIBS) $(MPI_CRAYDB_OBJECTS) -o $(PEXECUTABLE)

$(MPI_CRAYDB_OBJECTS): obj/%_craydb_par.o: src/%.cpp
	$(MPICC) -c $(DEPFLAGS) -o $@ $(CCC_CFLAGS) $(OPTIONS) $<

parallel-pathscale-debug: $(MPI_PCCDB_OBJECTS)
	$(MPICC) $(PCC_DBLFLAGS) $(FFTW_MPI) $(LIBS) $(MPI_PCCDB_OBJECTS) -o $(PEXECUTABLE)

$(MPI_PCCDB_OBJECTS): obj/%_pdb_par.o: src/%.cpp
	$(MPICC) -c $(DEPFLAGS) -o $@ $(PCC_DBCFLAGS) $(OPTIONS) $<

clean:
	@rm -f obj/*.o
	@rm -f obj/*/*.o
	@rm -f obj/*.d
	@rm -f obj/*/*.d

purge:
	@rm -f obj/*.o
	@rm -f obj/*/*.o
	@rm -f obj/*.d
	@rm -f obj/*/*.d
	@rm -f vampire-*

tidy:
	@rm -f *~
	@rm -f hdr/*~
	@rm -f src/*~
	@rm -f src/*/*~

tests:
	$(MAKE) -C developers/test/integration/
	$(MAKE) -C developers/test/unit/

# phony as vdc/ is also a directory name
.PHONY: vdc vdc-debug vdc-purge

vdc:
	$(MAKE) -C vdc/

vdc-debug:
	$(MAKE) -C vdc/ gcc-debug

vdc-purge:
	$(MAKE) -C vdc/ purge

install:
	echo "Preparing installation package"
	rm -rf vampire.pkg
	mkdir vampire.pkg
	mkdir vampire.pkg/bin
	cp vampire-* vampire.pkg/bin/
	cp vdc/vdc vampire.pkg/bin/
	mkdir vampire.pkg/examples
	cp input vampire.pkg/examples/
	cp Co.mat vampire.pkg/examples/
	sudo mv -f vampire.pkg /opt/vampire
	sudo echo "/opt/vampire/bin" > /etc/paths.d/vampire_path

uninstall:
	rm -rf /opt/vampire
	rm -f /etc/paths.d/vampire_path

.PHONY: manual manual-clean
manual:
	cd manual && xelatex -interaction=nonstopmode -halt-on-error vampire-manual.tex && bibtex vampire-manual && \
	    xelatex -interaction=nonstopmode -halt-on-error vampire-manual.tex && xelatex -interaction=nonstopmode -halt-on-error vampire-manual.tex

manual-clean:
	cd manual && rm -f vampire-manual.aux vampire-manual.log vampire-manual.out \
	    vampire-manual.toc vampire-manual.lof vampire-manual.lot vampire-manual.bbl vampire-manual.blg vampire-manual.pdf

# header dependencies written by previous compiles (see DEPFLAGS); last, so that no
# dependency rule becomes the default target
-include $(wildcard obj/*.d obj/*/*.d)
