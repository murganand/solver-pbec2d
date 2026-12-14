# Build the 2D driven-dissipative GPE solver.
#   make                      Intel ifx + threaded MKL (default)
#   make compiler=gnu         gfortran + MKL (GNU OpenMP threading layer)
#   make compiler=fftw        gfortran + system FFTW3 with OpenMP (libfftw3-dev)
#   make debug=1 ...          debug build (bounds checks, NaN init, profiling)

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

all: fft2d

fft2d: src/re_img_odgpe_2d.f90
	$(FC) $(FFLAGS) $(INCS) $< -o $@ $(LIBS)
	rm -f *.mod

clean:
	rm -f *.o *.mod fft2d

.PHONY: all clean
