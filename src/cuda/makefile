#--------------------------------------------------------------
#                 Makefile for cuda module
#--------------------------------------------------------------

NVCC_VERSION=$(shell nvcc --version | sed -n 's/.*release \([0-9.]*\).*/\1/p')
NVCC=nvcc -DCOMP='"NVCC $(NVCC_VERSION)"'

# Correct incompatibility with -Wsign-compare flag and nvcc
GCC_LDFLAGS := $(filter-out -Wsign-compare,$(GCC_LDFLAGS))

CUDALIBS=-L/usr/local/cuda/lib64/ -lcudart -lcusparse -lcurand -lcufft

# List module object filenames
CUDA_OBJECTS= \
	obj/cuda/config.o \
	obj/cuda/data.o \
	obj/cuda/dipole.o \
	obj/cuda/dipole_atomistic.o \
	obj/cuda/dipole_atomistic_fft.o \
	obj/cuda/exchange_fields.o \
	obj/cuda/external_fields.o \
	obj/cuda/fdt_monitor.o \
	obj/cuda/finalize.o \
	obj/cuda/hamr_fields.o \
	obj/cuda/initialize.o \
	obj/cuda/internal.o \
	obj/cuda/llg_heun.o \
	obj/cuda/monte_carlo.o \
	obj/cuda/neel.o \
	obj/cuda/rotate_spins.o \
	obj/cuda/quantum.o \
	obj/cuda/rotational_anisotropy.o \
	obj/cuda/spin_fields.o \
	obj/cuda/statistics.o \
	obj/cuda/thermal_fields.o \
	obj/cuda/transfer.o

# GPU architectures: machine code for every major architecture supported by this nvcc
# (devices of the same major version, e.g. sm_86, run the sm_80 code) plus PTX for newer
# devices. Override on the command line, e.g. make cuda CUDA_ARCH=-arch=native
CUDA_ARCH=-arch=all-major

# The device linked object for CUDA
CUDA_DLINK= obj/cuda/vampire_cuda.o

# set precision for cuda calculation
CUDA_PR= -DCUDA_DP
#CUDA_PR= -DCUDA_SP
#CUDA_PR= -DCUDA_MP

# set matrix format
CUDA_MATRIX_TYPE = CSR
#CUDA_MATRIX_TYPE = DIA
#CUDA_MATRIX_TYPE = ELL

#CUDA_CFLAGS= -O3 -I./hdr/cusplibrary-0.5.1 -I./hdr -DCUDA $(CUDA_ARCH) --use_fast_math -ftz=true -std=c++11

#CUDA 8.0+
#CUDA_CFLAGS= -O3 -I./hdr -DCUDA $(CUDA_ARCH) --use_fast_math -ftz=true -std=c++11 -Wno-deprecated-gpu-targets
#CUDA 10.0 +
CUDA_CFLAGS= -O3 -I./hdr -DCUDA $(CUDA_ARCH) --use_fast_math -ftz=true $(CXXSTD) -Wno-deprecated-gpu-targets -diag-suppress 549 -Wno-deprecated-declarations

$(CUDA_OBJECTS): obj/%.o: src/%.cu
	$(NVCC) $< -dc -o $@ $(CUDA_CFLAGS) $(CUDA_PR) -DCUDA_MATRIX=$(CUDA_MATRIX_TYPE)

# Target to link the CUDA enabled vampire
ifeq ($(shell uname -s), Darwin)
cuda-build: GCC_CFLAGS=$(LLVM_CFLAGS)
cuda-build: GCC_LDFLAGS=$(LLVM_LDFLAGS)
cuda-build: CUDALIBS=-lcudart -lcusparse -lcurand -lcufft
endif
cuda-build: GCC_CFLAGS += -DCUDA
cuda-build: $(OBJECTS) $(CUDA_OBJECTS)
	$(NVCC) $(CUDA_CFLAGS) $(GCC_LDFLAGS) $(LIBS) ${CUDALIBS} $(OBJECTS) $(CUDA_OBJECTS) -o $(CUDAEXECUTABLE)

# CUDA default target - cleans before building
.PHONY: cuda
cuda:
	$(MAKE) cuda-build

# $(MAKE) clean

# CUDA debug target
cuda-debug: CUDA_CFLAGS += -DCUDA_DEBUG -DCUDA_SPIN_DEBUG
cuda-debug: clean
cuda-debug: cuda-build

# CUDA debug target
cuda-profile: CUDA_CFLAGS += -DCUDA_DEBUG -DCUDA_SPIN_DEBUG --profile
cuda-profile: cuda-build

# CUDA dev target - use to build without cleaning first
.PHONY: cuda-dev
cuda-dev:
	$(MAKE) cuda-build
