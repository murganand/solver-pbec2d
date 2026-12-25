# Build the 2D driven-dissipative GPE solver.
#   make                      Intel ifx + threaded MKL (default)
#   make compiler=gnu         gfortran + MKL (GNU OpenMP threading layer)
#   make compiler=fftw        gfortran + system FFTW3 with OpenMP (libfftw3-dev)
#   make debug=1 ...          debug build (bounds checks, NaN init, profiling)
#   make gpu compiler=...     GPU version (CUDA C); build it on the machine with the GPU

compiler ?= intel
debug ?= 0

ifeq ($(compiler),intel)
	FC = ifx
	FFLAGS = -O3 -xHost -qopenmp -stand f08
	DFLAGS = -g -O0 -qopenmp -check all -traceback -stand f08
	INCS = -I$(MKLROOT)/include/fftw
	LIBS = -L$(MKLROOT)/lib/intel64 -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl
endif

ifeq ($(compiler),gnu)
	FC = gfortran
	FFLAGS = -O3 -march=native -fopenmp -std=f2008
	DFLAGS = -g -O0 -fopenmp -std=f2008 -Wall -fcheck=all -fbacktrace -finit-real=nan -pg
	INCS = -I$(MKLROOT)/include/fftw
	LIBS = -L$(MKLROOT)/lib/intel64 -Wl,--no-as-needed -lmkl_gf_lp64 -lmkl_gnu_thread -lmkl_core -lgomp -lpthread -lm -ldl
endif

ifeq ($(compiler),fftw)
	FC = gfortran
	FFLAGS = -O3 -march=native -fopenmp -std=f2008
	DFLAGS = -g -O0 -fopenmp -std=f2008 -Wall -fcheck=all -fbacktrace -finit-real=nan -pg
	INCS = -I/usr/include
	LIBS = -lfftw3_omp -lfftw3 -lm
endif

ifeq ($(debug),1)
	FFLAGS := $(DFLAGS)
endif

# CUDA C (only used by "make gpu")
CUDA_HOME ?= /usr/local/cuda
NVCC = $(CUDA_HOME)/bin/nvcc
CUDA_ARCH ?= native
NVFLAGS = -O3 -arch=$(CUDA_ARCH)
CUDA_LIBS = -L$(CUDA_HOME)/lib64 -Wl,-rpath,$(CUDA_HOME)/lib64 -lcufft -lcudart -lstdc++

MODULES = src/odgpe_modules.f90
GPU_SOURCES = $(MODULES) src/pbec2d_cuda_interface.f90 src/re_img_odgpe_2d_gpu.f90

all: fft2d

# CPU version
fft2d: $(MODULES) src/re_img_odgpe_2d.f90
	$(FC) $(FFLAGS) $(INCS) $^ -o $@ $(LIBS)
	rm -f *.mod

# GPU version
gpu: fft2d_gpu

fft2d_gpu: $(GPU_SOURCES) pbec2d_cuda.o
	$(FC) $(FFLAGS) $(INCS) $^ -o $@ $(LIBS) $(CUDA_LIBS)
	rm -f *.mod

pbec2d_cuda.o: src/pbec2d_cuda.cu
	$(NVCC) $(NVFLAGS) -c $< -o $@

clean:
	rm -f *.o *.mod fft2d fft2d_gpu

.PHONY: all gpu clean
