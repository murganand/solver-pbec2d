# vortex-2d-solver

Driven-dissipative coupled photon-exciton Gross-Pitaevskii solver for a 2D polariton fluid
driven by two counterpropagating coherent pumps, with Gaussian-correlated photonic disorder.
The model and parameters follow Depaepe, Ouahrouche, Amo & Hainaut, PRB 114, 144501 (2026).

Fortran 2008 + OpenMP + FFTW3 interface (Intel MKL or system FFTW).

## Build

    make                    # ifx + threaded MKL
    make compiler=gnu       # gfortran + MKL
    make compiler=fftw      # gfortran + system FFTW3 (apt install gfortran libfftw3-dev)
    make debug=1 ...        # debug build

GPU version (CUDA C, double precision; needs `nvcc`, build it on the machine with the GPU):

    make gpu compiler=gnu   # or intel / fftw, as above; gives ./fft2d_gpu

`fft2d_gpu` reads the same `config.txt` and writes the same files as `fft2d`. Source layout:

| File | Content |
| --- | --- |
| `src/odgpe_modules.f90` | parameters, setup, CPU time stepping, output (shared) |
| `src/re_img_odgpe_2d.f90` | CPU main program |
| `src/re_img_odgpe_2d_gpu.f90` | GPU main program (Fortran 2008) |
| `src/pbec2d_cuda.cu` | CUDA C time stepping |
| `src/pbec2d_cuda_interface.f90` | Fortran interfaces to the CUDA C routines |

`python3 compare_runs.py RUN1 RUN2` compares the final fields and time series of two runs.

## Run

Put `config.txt` in the run directory and run `./fft2d` there. Outputs:

| File | Content |
| --- | --- |
| `run_log.txt` | parameters and wall time |
| `dyn/timeseries.txt` | t, N_C, N_X, central photon and exciton densities |
| `dyn/re2d-dyn-NNN.txt`, `phase/re2d-phase-NNN.txt` | ASCII snapshots (SNAP_FORMAT 0) |
| `dyn/psiC-NNNN.bin` | binary complex psi_C snapshots, Fortran order (SNAP_FORMAT 1) |
| `final/psiC.bin`, `final/psiX.bin` (+ ASCII re/im) | final fields |
| `disorder.txt`, `disorder.bin`, `trap.txt` | W(r) and \|F_inc\|^2 |

Python: `vortex_io.py` reads the config and outputs; `fig-dyn.py` plots density and phase
snapshots; `fourier_den.py` plots the momentum spectrum in the central region.

## Conventions

- Units: energy hbar*Omega'/2, time tau0' = 2/Omega' = 0.80 ps, length l_C' = 1.38 um.
- The code uses +Delta_C psi_C with Delta_C = omega_C - omega_p, so the laser detuning from the
  lower polariton is Delta = 2 - DEL_C (DEL_C = 1.78 means Delta = 0.22).
- Rabi coupling: i dpsi_C/dt = ... - 2 psi_X (as in the PRB).
- Pump profile: the cubic cut uses sigma_c^2 and each beam is kept on its outer side only.
  This reproduces the PRB's quoted 57 l0 lobe spacing. The PRB Eq. (B1) as printed (sigma_c^3)
  does not.
- Pump coupling sqrt(gamma_C/2) uses the local, edge-enhanced gamma_C(r) by default
  (PUMP_LOCAL_GAMMA 1, as in the original code). This matters where the pump overlaps the
  absorbing border: in a 128 x 128 test box it changed psi_C by 21 %.

## Time stepping and accuracy

Symmetric splitting D(dt/2) R(dt/2) K(dt) R(dt/2) D(dt/2): the local photon step (losses,
detuning, disorder, pump) and the exciton Kerr step are solved exactly, the Rabi coupling is an
exact rotation, and the kinetic step is exact in Fourier space.

Test (2026-12-14, 256 x 256, dx = 0.5, F_inc = 1.2, no ramp, t = 40, gfortran + FFTW, 1 thread):

| Code | dt halvings: successive relative change in psi_C | Ratio | Time per run at dt = 0.01 |
| --- | --- | --- | --- |
| original | 4.2e-4, 2.3e-4, 1.2e-4 | 1.9 (1st order) | 19 s (4 threads) |
| this | 5.3e-5, 1.3e-5, 3.4e-6 | 4.0 (2nd order) | 10 s (4 threads) |

At dt = 0.00125 the two codes agree to 1.3e-4, which is the original code's own time-step error.
In this test the new code at dt = 0.01 is already more accurate than the original at
dt = 0.00125. Check this at production size before increasing DT.

### GPU version

Test (2026-12-26, Fig. 2c: 512 x 512, dt = 0.0025, F_inc = 1.2, t = 2000, on the server rtxpro):

| Version | Time per step | Whole run |
| --- | --- | --- |
| CPU, gfortran + MKL, 32 pinned threads (EPYC 9334) | 1.12 ms | 896 s |
| GPU, CUDA C (RTX PRO 5000 Blackwell) | 0.23 ms | 183 s |

Relative difference between the two in psi_C: 1.5e-12 at t = 50, 1.5e-9 at t = 1000, 1.5e-7 at
t = 2000 (growing round-off). The time series of N_C and N_X agree to about 1e-10.

## Known limitations

- sigma_W = 0.36 is smaller than dx = 0.5, so the grid truncates the disorder spectrum.
- No anti-aliasing (zero padding) of the nonlinear term.
- RANDOM_SEED streams differ between compilers. To reuse the same disorder, set W_FILE to a saved
  `disorder.bin`.
