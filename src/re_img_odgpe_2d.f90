!==========================================================================================
!  CPU main program of the 2D driven-dissipative photon-exciton solver.
!  Model, time stepping and all routines are described in odgpe_modules.f90.
!==========================================================================================
PROGRAM ODGPE2D
   USE COMM_DATA
   USE ODGPE_DATA
   USE FFTW3
   USE FFTW_DATA
   USE ODGPE_ROUTINES
   !$ USE OMP_LIB
   IMPLICIT NONE
   INTEGER :: II, SNAP_STRIDE, NO_SNAP, ULOG, UTS
   INTEGER(C_INT) :: IRET
   INTEGER :: C0, C1, CRATE
   REAL(DP) :: TI, RAMP

   CALL SYSTEM_CLOCK(C0, CRATE)
   CALL READ_CONFIG('config.txt')

   IF (MOD(NX, 2) /= 0 .OR. MOD(NY, 2) /= 0) ERROR STOP 'NX and NY must be even'
   NX2 = NX/2
   NY2 = NY/2
   LX = NX*DX
   LY = NY*DY
   N_ITER = NINT(T_RUN/DT)
   SNAP_STRIDE = MAX(1, N_ITER/MAX(1, SNAP))
   TS_STRIDE = MAX(1, NINT(TS_EVERY/DT))
   IF (SNAP_FORMAT == 0 .AND. N_ITER/SNAP_STRIDE > 999) &
      ERROR STOP 'More than 999 ASCII snapshots: reduce SNAP or use SNAP_FORMAT 1'
   IF (FFTW_THREADS <= 0) FFTW_THREADS = MAX(1, OPENMP_THREADS)

   CALL EXECUTE_COMMAND_LINE('mkdir -p dyn phase final')
   !$ CALL OMP_SET_NUM_THREADS(OPENMP_THREADS)
   CALL ALLOCATE_VARIABLES()

   IRET = FFTW_INIT_THREADS()
   IF (IRET == 0) THEN
      WRITE (*, *) 'Warning: FFTW thread initialisation failed; using 1 thread.'
      FFTW_THREADS = 1
   END IF
   CALL FFTW_PLAN_WITH_NTHREADS(INT(FFTW_THREADS, C_INT))
   PLANFXY = FFTW_PLAN_DFT_2D(INT(NY, C_INT), INT(NX, C_INT), CPC, CPC_F, FFTW_FORWARD, &
                              IOR(FFTW_ESTIMATE, FFTW_UNALIGNED))
   PLANBXY = FFTW_PLAN_DFT_2D(INT(NY, C_INT), INT(NX, C_INT), CPC_F, CPC, FFTW_BACKWARD, &
                              IOR(FFTW_ESTIMATE, FFTW_UNALIGNED))

   CALL INITIALIZE()
   CALL SETUP_ABSORB()
   CALL DISORDER()
   CALL FINC_PUMP()
   CALL SETUP_PROPAGATORS()

   CALL WRITE_ASCII('trap.txt', ABS(FINC)**2)
   CALL WRITE_ASCII('disorder.txt', W)
   BLOCK
      INTEGER :: UW
      OPEN (NEWUNIT=UW, FILE='disorder.bin', ACCESS='STREAM', FORM='UNFORMATTED', &
            STATUS='REPLACE', ACTION='WRITE')
      WRITE (UW) W
      CLOSE (UW)
   END BLOCK

   OPEN (NEWUNIT=ULOG, FILE='run_log.txt', STATUS='REPLACE', ACTION='WRITE')
   WRITE (ULOG, '(A,2I8)') 'NX, NY        = ', NX, NY
   WRITE (ULOG, '(A,2F12.6)') 'DX, DY        = ', DX, DY
   WRITE (ULOG, '(A,2F12.4)') 'LX, LY        = ', LX, LY
   WRITE (ULOG, '(A,ES12.4,I12)') 'DT, N_ITER    = ', DT, N_ITER
   WRITE (ULOG, '(A,2I8)') 'OMP, FFTW thr = ', OPENMP_THREADS, FFTW_THREADS
   WRITE (ULOG, '(A,4F10.5)') 'DEL_C,X GAM_C,X = ', DEL_C, DEL_X, GAM_C, GAM_X
   WRITE (ULOG, '(A,3ES12.4)') 'FINC0, KP, W0 = ', FINC0, KP, W0
   FLUSH (ULOG)

   OPEN (NEWUNIT=UTS, FILE='dyn/timeseries.txt', STATUS='REPLACE', ACTION='WRITE')
   WRITE (UTS, '(A)') '#   t        N_C               N_X               |psiC(0)|^2       |psiX(0)|^2'

   TI = 0.0_DP
   NO_SNAP = 0
   CALL WRITE_SNAPSHOT(0)
   CALL WRITE_TIMESERIES(UTS, TI)

   DO II = 1, N_ITER
      IF (SWITCH_PUMP == 1) THEN
         RAMP = 1.0_DP - EXP(-(TI + 0.5_DP*DT)/T_RAMP)
      ELSE
         RAMP = 1.0_DP
      END IF
      CALL STEP_D(RAMP)
      CALL STEP_R()
      CALL STEP_K()
      CALL STEP_R()
      CALL STEP_D(RAMP)
      TI = REAL(II, DP)*DT
      IF (MOD(II, TS_STRIDE) == 0) CALL WRITE_TIMESERIES(UTS, TI)
      IF (MOD(II, SNAP_STRIDE) == 0) THEN
         NO_SNAP = NO_SNAP + 1
         CALL WRITE_SNAPSHOT(NO_SNAP)
      END IF
   END DO
   CLOSE (UTS)

   CALL WRITE_ASCII('final/psiC_re.txt', REAL(CPC, KIND=DP))
   CALL WRITE_ASCII('final/psiC_im.txt', AIMAG(CPC))
   CALL WRITE_ASCII('final/psiX_re.txt', REAL(CPX, KIND=DP))
   CALL WRITE_ASCII('final/psiX_im.txt', AIMAG(CPX))
   CALL WRITE_BINARY('final/psiC.bin', CPC)
   CALL WRITE_BINARY('final/psiX.bin', CPX)

   CALL FFTW_DESTROY_PLAN(PLANFXY)
   CALL FFTW_DESTROY_PLAN(PLANBXY)
   CALL FFTW_CLEANUP_THREADS()
   CALL FREE_VARIABLES()
   CALL SYSTEM_CLOCK(C1)
   WRITE (ULOG, '(A,F12.2,A)') 'Wall time: ', REAL(C1 - C0, DP)/REAL(CRATE, DP), ' s'
   CLOSE (ULOG)
END PROGRAM ODGPE2D
