!==========================================================================================
!  Fortran 2008 interfaces to the CUDA C routines in pbec2d_cuda.cu.
!
!  A later CUDA Fortran version can supply a module with the same routine names, so that the
!  main program re_img_odgpe_2d_gpu.f90 stays as it is.
!==========================================================================================
MODULE PBEC2D_GPU
   USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_DOUBLE, C_DOUBLE_COMPLEX
   IMPLICIT NONE

   INTERFACE

      ! Allocate GPU memory and copy the precomputed factors
      SUBROUTINE GPU_INIT(NX, NY, EAC, DRV, EKIN, XFAC_RE, XFAC_IM, FACNX, RCOS, RSIN) &
         BIND(C, NAME='pbec2d_gpu_init')
         IMPORT :: C_INT, C_DOUBLE, C_DOUBLE_COMPLEX
         INTEGER(C_INT), VALUE :: NX, NY
         COMPLEX(C_DOUBLE_COMPLEX), INTENT(IN) :: EAC(*), DRV(*), EKIN(*)
         REAL(C_DOUBLE), VALUE :: XFAC_RE, XFAC_IM, FACNX, RCOS, RSIN
      END SUBROUTINE GPU_INIT

      ! CPU -> GPU
      SUBROUTINE GPU_UPLOAD(CPC, CPX) BIND(C, NAME='pbec2d_gpu_upload')
         IMPORT :: C_DOUBLE_COMPLEX
         COMPLEX(C_DOUBLE_COMPLEX), INTENT(IN) :: CPC(*), CPX(*)
      END SUBROUTINE GPU_UPLOAD

      ! GPU -> CPU
      SUBROUTINE GPU_DOWNLOAD(CPC, CPX) BIND(C, NAME='pbec2d_gpu_download')
         IMPORT :: C_DOUBLE_COMPLEX
         COMPLEX(C_DOUBLE_COMPLEX), INTENT(INOUT) :: CPC(*), CPX(*)
      END SUBROUTINE GPU_DOWNLOAD

      ! Advance by N_STEPS; RAMP(s) is the pump ramp at the middle of step s
      SUBROUTINE GPU_ADVANCE(N_STEPS, RAMP) BIND(C, NAME='pbec2d_gpu_advance')
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: N_STEPS
         REAL(C_DOUBLE), INTENT(IN) :: RAMP(*)
      END SUBROUTINE GPU_ADVANCE

      ! Free GPU memory
      SUBROUTINE GPU_FINALIZE() BIND(C, NAME='pbec2d_gpu_finalize')
      END SUBROUTINE GPU_FINALIZE

   END INTERFACE

END MODULE PBEC2D_GPU
