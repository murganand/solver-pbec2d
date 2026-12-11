ifndef $(compiler)
	compiler = intel
endif

ifeq ($(compiler),gnu)
	FC = gfortran 
	FFLAGS = -g -fbacktrace -O3 -Wall -fopenmp -finit-real=nan -pg -Wno-maybe-uninitialized
	FFTW_INCS = -I$(MKLROOT)/include/fftw
	MKL_LIB_PATH = -L$(MKLROOT)/lib/intel64
	FLIBS = -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lpthread -lm -ldl
endif


ifeq ($(compiler),intel)
	FC = ifx
	FFLAGS = -g -O0 -O3 -Ofast -qopenmp -xHost -fp-model strict
	FFTW_INCS = -I$(MKLROOT)/include/fftw
	MKL_LIB_PATH = -L$(MKLROOT)/lib/intel64
	FLIBS = -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lpthread -lm -ldl
endif

all: fft2d

fft2d: clean futil
	$(FC) $(FFLAGS) $(FFTW_INCS) -c src/re_img_odgpe_2d.f90 
	$(FC) $(FFLAGS) $(FFTW_INCS) re_img_odgpe_2d.o futil.o $(MKL_LIB_PATH) $(FLIBS) -o fft2d
	rm -f re_img_odgpe_2d.o futil.o

futil:
	$(FC) $(FFLAGS) $(FFTW_INCS) -c src/futil.f90 -o futil.o

clean: 
	rm -f *.o *.mod fft2d
	 

