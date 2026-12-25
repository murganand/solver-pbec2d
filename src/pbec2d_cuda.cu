/*==========================================================================================
 *  CUDA C backend of the 2D driven-dissipative photon-exciton solver.
 *
 *  Model (same dimensionless units as odgpe_modules.f90):
 *
 *    i dpsi_C/dt = ( Delta_C - lap + W(r) - i gamma_C(r)/2 ) psi_C
 *                  + i sqrt(gamma_C/2) f(t) F_inc(r) - 2 psi_X
 *    i dpsi_X/dt = ( Delta_X + |psi_X|^2 - i gamma_X/2 ) psi_X - 2 psi_C
 *
 *  One time step is the same symmetric splitting as in the Fortran code:
 *
 *      D(dt/2)  R(dt/2)  K(dt)  R(dt/2)  D(dt/2)
 *
 *    D : loss, detuning, disorder, pump (photon) and Kerr shift (exciton)
 *    R : Rabi rotation between photon and exciton
 *    K : photon kinetic energy, in Fourier space
 *
 *  Division of work:
 *    Fortran : reads config.txt, builds disorder, pump and propagators, writes the files.
 *    CUDA C  : keeps the two fields on the GPU and advances them in time.
 *
 *  Array layout: Fortran psi(i,j), i = 1..nx, j = 1..ny, is stored with i running fastest.
 *  Here it is a flat array with k = i + nx*j (i, j from 0). All kernels except the FFT act
 *  on each point separately, so they only need the flat index k.
 *
 *  Precision: double throughout (cuDoubleComplex, cuFFT Z2Z).
 *==========================================================================================*/

#include <stdio.h>
#include <stdlib.h>

#include <cuda_runtime.h>
#include <cuComplex.h>
#include <cufft.h>


/*------------------------------------------------------------------------------------------
 *  Error checks: print where the failure happened and stop.
 *------------------------------------------------------------------------------------------*/
static void check_cuda(cudaError_t code, const char *file, int line)
{
    if (code != cudaSuccess) {
        fprintf(stderr, "CUDA error: %s (%s, line %d)\n", cudaGetErrorString(code), file, line);
        exit(EXIT_FAILURE);
    }
}

static void check_cufft(cufftResult code, const char *file, int line)
{
    if (code != CUFFT_SUCCESS) {
        fprintf(stderr, "cuFFT error: code %d (%s, line %d)\n", (int) code, file, line);
        exit(EXIT_FAILURE);
    }
}

#define CHECK_CUDA(call)  check_cuda((call), __FILE__, __LINE__)
#define CHECK_CUFFT(call) check_cufft((call), __FILE__, __LINE__)


/*------------------------------------------------------------------------------------------
 *  Constants of one time step, computed once by the Fortran routine SETUP_PROPAGATORS.
 *------------------------------------------------------------------------------------------*/
typedef struct {
    cuDoubleComplex exciton_factor;  /* exp(-gamma_X dt/4) * exp(-i Delta_X dt/2)          */
    double kerr_time;                /* (1 - exp(-gamma_X dt/2)) / gamma_X                 */
    double rabi_cos;                 /* cos(dt)                                            */
    double rabi_sin;                 /* sin(dt)                                            */
} StepConstants;


/*------------------------------------------------------------------------------------------
 *  Data kept between calls. Names starting with d_ are arrays in GPU memory.
 *------------------------------------------------------------------------------------------*/
static const int BLOCK_SIZE = 256;   /* threads per block */

static int n_points = 0;             /* nx * ny                       */
static int n_blocks = 0;             /* blocks needed for n_points    */

static StepConstants constants;
static cufftHandle fft_plan;

static cuDoubleComplex *d_psi_c   = NULL;   /* photon field                                */
static cuDoubleComplex *d_psi_x   = NULL;   /* exciton field                               */
static cuDoubleComplex *d_decay   = NULL;   /* EAC : exp(-a dt/2)                          */
static cuDoubleComplex *d_drive   = NULL;   /* DRV : pump added in half a step, at f(t)=1  */
static cuDoubleComplex *d_kinetic = NULL;   /* EKIN: exp(-i k^2 dt) / (nx ny)              */


/*==========================================================================================
 *  Operations at one grid point
 *==========================================================================================*/

/* D(dt/2): exact local evolution of both fields. "ramp" is the pump ramp f(t). */
__device__ __forceinline__
void local_half_step(cuDoubleComplex *psi_c, cuDoubleComplex *psi_x,
                     cuDoubleComplex decay, cuDoubleComplex drive,
                     double ramp, StepConstants sc)
{
    /* photon: decay and detuning, plus the pump */
    cuDoubleComplex c = cuCmul(decay, *psi_c);
    c.x += ramp * drive.x;
    c.y += ramp * drive.y;

    /* exciton: Kerr phase exp(-i n kerr_time), with n the density before the step */
    double density = psi_x->x * psi_x->x + psi_x->y * psi_x->y;
    double sin_phase, cos_phase;
    sincos(-density * sc.kerr_time, &sin_phase, &cos_phase);
    cuDoubleComplex kerr = make_cuDoubleComplex(cos_phase, sin_phase);

    /* exciton: loss and detuning */
    cuDoubleComplex x = cuCmul(cuCmul(sc.exciton_factor, *psi_x), kerr);

    *psi_c = c;
    *psi_x = x;
}


/* R(dt/2): exact Rabi rotation,
 *     psi_C -> cos * psi_C + i sin * psi_X
 *     psi_X -> cos * psi_X + i sin * psi_C                                                 */
__device__ __forceinline__
void rabi_half_step(cuDoubleComplex *psi_c, cuDoubleComplex *psi_x, StepConstants sc)
{
    cuDoubleComplex c = *psi_c;
    cuDoubleComplex x = *psi_x;

    psi_c->x = sc.rabi_cos * c.x - sc.rabi_sin * x.y;
    psi_c->y = sc.rabi_cos * c.y + sc.rabi_sin * x.x;

    psi_x->x = sc.rabi_cos * x.x - sc.rabi_sin * c.y;
    psi_x->y = sc.rabi_cos * x.y + sc.rabi_sin * c.x;
}


/*==========================================================================================
 *  Kernels: one GPU thread per grid point.
 *  D and R are done in the same kernel, because this halves the memory traffic.
 *==========================================================================================*/

/* First part of the step: D(dt/2), then R(dt/2) */
__global__
void kernel_before_kinetic(cuDoubleComplex *psi_c, cuDoubleComplex *psi_x,
                           const cuDoubleComplex *decay, const cuDoubleComplex *drive,
                           double ramp, StepConstants sc, int n)
{
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= n) return;

    cuDoubleComplex c = psi_c[k];
    cuDoubleComplex x = psi_x[k];

    local_half_step(&c, &x, decay[k], drive[k], ramp, sc);
    rabi_half_step(&c, &x, sc);

    psi_c[k] = c;
    psi_x[k] = x;
}


/* Kinetic factor in Fourier space (the FFT normalisation 1/(nx ny) is already included) */
__global__
void kernel_kinetic(cuDoubleComplex *psi_k, const cuDoubleComplex *kinetic, int n)
{
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= n) return;

    psi_k[k] = cuCmul(psi_k[k], kinetic[k]);
}


/* Last part of the step: R(dt/2), then D(dt/2) */
__global__
void kernel_after_kinetic(cuDoubleComplex *psi_c, cuDoubleComplex *psi_x,
                          const cuDoubleComplex *decay, const cuDoubleComplex *drive,
                          double ramp, StepConstants sc, int n)
{
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= n) return;

    cuDoubleComplex c = psi_c[k];
    cuDoubleComplex x = psi_x[k];

    rabi_half_step(&c, &x, sc);
    local_half_step(&c, &x, decay[k], drive[k], ramp, sc);

    psi_c[k] = c;
    psi_x[k] = x;
}


/*==========================================================================================
 *  Small helpers for GPU memory
 *==========================================================================================*/

/* Allocate a complex array of n_points on the GPU */
static cuDoubleComplex *new_gpu_array(void)
{
    cuDoubleComplex *d_array = NULL;
    CHECK_CUDA(cudaMalloc(&d_array, n_points * sizeof(cuDoubleComplex)));
    return d_array;
}

static void copy_to_gpu(cuDoubleComplex *d_array, const cuDoubleComplex *h_array)
{
    CHECK_CUDA(cudaMemcpy(d_array, h_array, n_points * sizeof(cuDoubleComplex),
                          cudaMemcpyHostToDevice));
}

static void copy_from_gpu(cuDoubleComplex *h_array, const cuDoubleComplex *d_array)
{
    CHECK_CUDA(cudaMemcpy(h_array, d_array, n_points * sizeof(cuDoubleComplex),
                          cudaMemcpyDeviceToHost));
}


/*==========================================================================================
 *  Routines called from Fortran (interfaces in pbec2d_cuda_interface.f90)
 *==========================================================================================*/

/* Allocate GPU memory, copy the precomputed factors and create the FFT plan */
extern "C"
void pbec2d_gpu_init(int nx, int ny,
                     const cuDoubleComplex *decay,
                     const cuDoubleComplex *drive,
                     const cuDoubleComplex *kinetic,
                     double exciton_factor_re, double exciton_factor_im,
                     double kerr_time, double rabi_cos, double rabi_sin)
{
    n_points = nx * ny;
    n_blocks = (n_points + BLOCK_SIZE - 1) / BLOCK_SIZE;

    constants.exciton_factor = make_cuDoubleComplex(exciton_factor_re, exciton_factor_im);
    constants.kerr_time = kerr_time;
    constants.rabi_cos  = rabi_cos;
    constants.rabi_sin  = rabi_sin;

    /* fields */
    d_psi_c = new_gpu_array();
    d_psi_x = new_gpu_array();

    /* precomputed factors */
    d_decay   = new_gpu_array();
    d_drive   = new_gpu_array();
    d_kinetic = new_gpu_array();
    copy_to_gpu(d_decay, decay);
    copy_to_gpu(d_drive, drive);
    copy_to_gpu(d_kinetic, kinetic);

    /* cuFFT expects the slowest dimension first, so the order is (ny, nx) */
    CHECK_CUFFT(cufftPlan2d(&fft_plan, ny, nx, CUFFT_Z2Z));

    /* report which card is used */
    int device;
    cudaDeviceProp prop;
    CHECK_CUDA(cudaGetDevice(&device));
    CHECK_CUDA(cudaGetDeviceProperties(&prop, device));
    printf("GPU %d: %s\n", device, prop.name);
    fflush(stdout);
}


/* Copy both fields from the CPU to the GPU */
extern "C"
void pbec2d_gpu_upload(const cuDoubleComplex *psi_c, const cuDoubleComplex *psi_x)
{
    copy_to_gpu(d_psi_c, psi_c);
    copy_to_gpu(d_psi_x, psi_x);
}


/* Copy both fields from the GPU to the CPU */
extern "C"
void pbec2d_gpu_download(cuDoubleComplex *psi_c, cuDoubleComplex *psi_x)
{
    copy_from_gpu(psi_c, d_psi_c);
    copy_from_gpu(psi_x, d_psi_x);
}


/* Advance both fields by n_steps. ramp[s] is the pump ramp f(t) at the middle of step s. */
extern "C"
void pbec2d_gpu_advance(int n_steps, const double *ramp)
{
    for (int s = 0; s < n_steps; s++) {

        /* D(dt/2) R(dt/2) */
        kernel_before_kinetic<<<n_blocks, BLOCK_SIZE>>>(d_psi_c, d_psi_x, d_decay, d_drive,
                                                        ramp[s], constants, n_points);

        /* K(dt): forward FFT, kinetic factor, backward FFT (all in place) */
        CHECK_CUFFT(cufftExecZ2Z(fft_plan, d_psi_c, d_psi_c, CUFFT_FORWARD));
        kernel_kinetic<<<n_blocks, BLOCK_SIZE>>>(d_psi_c, d_kinetic, n_points);
        CHECK_CUFFT(cufftExecZ2Z(fft_plan, d_psi_c, d_psi_c, CUFFT_INVERSE));

        /* R(dt/2) D(dt/2) */
        kernel_after_kinetic<<<n_blocks, BLOCK_SIZE>>>(d_psi_c, d_psi_x, d_decay, d_drive,
                                                       ramp[s], constants, n_points);
    }

    /* Kernels run asynchronously: wait for them, and catch any error they raised */
    CHECK_CUDA(cudaGetLastError());
    CHECK_CUDA(cudaDeviceSynchronize());
}


/* Free the FFT plan and all GPU memory */
extern "C"
void pbec2d_gpu_finalize(void)
{
    CHECK_CUFFT(cufftDestroy(fft_plan));

    CHECK_CUDA(cudaFree(d_psi_c));
    CHECK_CUDA(cudaFree(d_psi_x));
    CHECK_CUDA(cudaFree(d_decay));
    CHECK_CUDA(cudaFree(d_drive));
    CHECK_CUDA(cudaFree(d_kinetic));
}
