!==========================================================================================
!  Driven-dissipative coupled photon-exciton Gross-Pitaevskii solver in 2D
!  (counterpropagating coherent pumps, Gaussian-correlated photonic disorder).
!
!  Dimensionless model (units: energy hbar*Omega'/2, time tau0' = 2/Omega', length l_C'):
!
!    i dpsi_C/dt = ( Delta_C - lap + W(r) - i gamma_C(r)/2 ) psi_C
!                  + i sqrt(gamma_C/2) f(t) F_inc(r) - 2 psi_X
!    i dpsi_X/dt = ( Delta_X + |psi_X|^2 - i gamma_X/2 ) psi_X - 2 psi_C
!
!  with Delta_{C,X} = omega_{C,X} - omega_p. Note the sign: +Delta_C here, so that for
!  omega_C = omega_X the pump sits Delta above the lower polariton when Delta_C = 2 - Delta.
!  gamma_C(r) is increased near the box edges (absorbing border). The pump coupling uses
!  sqrt(gamma_C(r)/2) with the local gamma_C(r) by default (PUMP_LOCAL_GAMMA 1, as in the
!  original code); PUMP_LOCAL_GAMMA 0 uses the bulk GAM_C. The two differ wherever the pump
!  overlaps the absorbing border.
!
!  Time stepping: symmetric (Strang) splitting, second order in DT:
!      D(DT/2) R(DT/2) K(DT) R(DT/2) D(DT/2)
!    D : local diagonal part, solved exactly
!          photon : affine ODE dpsi/dt = -a psi + b, a = gamma_C(r)/2 + i(Delta_C + W(r)),
!                   b = sqrt(gamma_C/2) f(t) F_inc(r)   (f frozen at the step midpoint)
!          exciton: decay + detuning + Kerr, exact: n(t) = n0 exp(-gamma_X t)
!    R : Rabi rotation (exact 2x2)
!    K : kinetic term of the photon, exact in Fourier space
!
!  Standard: ISO Fortran 2008 + OpenMP + FFTW3 Fortran 2003 interface (FFTW or MKL).
!==========================================================================================
MODULE FFTW3
   USE, INTRINSIC :: ISO_C_BINDING
   IMPLICIT NONE
   INCLUDE 'fftw3.f03'
END MODULE FFTW3

MODULE COMM_DATA
   USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: DP => REAL64
   IMPLICIT NONE
   REAL(DP), PARAMETER :: PI = 4.0_DP*ATAN(1.0_DP)
   REAL(DP), PARAMETER :: TWO_PI = 2.0_DP*PI
   COMPLEX(DP), PARAMETER :: CI = (0.0_DP, 1.0_DP)
   INTEGER :: N_ITER, SNAP, TS_STRIDE
   INTEGER :: OPENMP_THREADS = 1, FFTW_THREADS = 0
   INTEGER :: NX, NY, NX2, NY2
   REAL(DP) :: DX, DY, DT
   REAL(DP) :: T_RAMP, T_RUN, TS_EVERY = 0.5_DP
   REAL(DP) :: LX, LY
END MODULE COMM_DATA

MODULE ODGPE_DATA
   USE COMM_DATA, ONLY: DP
   IMPLICIT NONE
   ! SWITCH_PUMP = 1: ramp f(t) = 1 - exp(-t/T_RAMP); 0: constant pump from t = 0
   INTEGER :: SWITCH_PUMP = 1, OPTION = 1, ABSORB_BORDER = 1
   INTEGER :: SEED = 0
   ! SNAP_FORMAT = 0: legacy ASCII density/phase files; 1: binary complex psi_C (stream)
   INTEGER :: SNAP_FORMAT = 0
   INTEGER :: PUMP_LOCAL_GAMMA = 1
   INTEGER, PARAMETER :: SUPER_POW = 20
   REAL(DP) :: DEL_C, DEL_X, GAM_C, GAM_X
   REAL(DP) :: SIGMA_W, W0
   REAL(DP) :: SIGMA_X, SIGMA_Y, SIGMA_C, D_SHIFT, FINC0, KP
   CHARACTER(LEN=256) :: W_FILE = ''
   REAL(DP), DIMENSION(:), ALLOCATABLE :: X, Y, KX2, KY2
   REAL(DP), DIMENSION(:, :), ALLOCATABLE :: W, GAMC
   COMPLEX(DP), DIMENSION(:, :), ALLOCATABLE, TARGET :: CPC, CPX, CPC_F, CP_TMP, CPF_TMP
   COMPLEX(DP), DIMENSION(:, :), ALLOCATABLE :: FINC
   ! precomputed propagators
   COMPLEX(DP), DIMENSION(:, :), ALLOCATABLE :: EAC     ! exp(-a DT/2)
   COMPLEX(DP), DIMENSION(:, :), ALLOCATABLE :: DRV     ! sqrt(GAM_C/2) F (1-exp(-a DT/2))/a
   COMPLEX(DP), DIMENSION(:, :), ALLOCATABLE :: EKIN    ! exp(-i k^2 DT)/(NX NY)
   REAL(DP) :: AMPX, FACNX
   COMPLEX(DP) :: PHX
   REAL(DP) :: RCOS, RSIN
END MODULE ODGPE_DATA

MODULE FFTW_DATA
   USE, INTRINSIC :: ISO_C_BINDING
   IMPLICIT NONE
   TYPE(C_PTR) :: PLANFXY, PLANBXY
END MODULE FFTW_DATA

!##########################################################################################
MODULE ODGPE_ROUTINES
   USE COMM_DATA
   USE ODGPE_DATA
   USE FFTW3
   USE FFTW_DATA
   IMPLICIT NONE
CONTAINS

   SUBROUTINE READ_CONFIG(FNAME)
      CHARACTER(LEN=*), INTENT(IN) :: FNAME
      INTEGER :: U, IOS
      CHARACTER(LEN=256) :: LINE, VAL
      CHARACTER(LEN=64) :: KEY
      OPEN (NEWUNIT=U, FILE=FNAME, STATUS='OLD', ACTION='READ', IOSTAT=IOS)
      IF (IOS /= 0) ERROR STOP "Error: couldn't open config.txt"
      DO
         READ (U, '(A)', IOSTAT=IOS) LINE
         IF (IOS /= 0) EXIT
         LINE = ADJUSTL(LINE)
         IF (LEN_TRIM(LINE) == 0) CYCLE
         IF (LINE(1:1) == '#') CYCLE
         READ (LINE, *, IOSTAT=IOS) KEY, VAL
         IF (IOS /= 0) THEN
            WRITE (*, '(2A)') 'Warning: ignoring config line: ', TRIM(LINE)
            CYCLE
         END IF
         SELECT CASE (TRIM(KEY))
         CASE ('OPTION'); READ (VAL, *) OPTION
         CASE ('SWITCH_PUMP'); READ (VAL, *) SWITCH_PUMP
         CASE ('OPENMP_THREADS'); READ (VAL, *) OPENMP_THREADS
         CASE ('FFTW_THREADS'); READ (VAL, *) FFTW_THREADS
         CASE ('NX'); READ (VAL, *) NX
         CASE ('NY'); READ (VAL, *) NY
         CASE ('DX'); READ (VAL, *) DX
         CASE ('DY'); READ (VAL, *) DY
         CASE ('DT'); READ (VAL, *) DT
         CASE ('T_RAMP'); READ (VAL, *) T_RAMP
         CASE ('T_RUN'); READ (VAL, *) T_RUN
         CASE ('SNAP'); READ (VAL, *) SNAP
         CASE ('SNAP_FORMAT'); READ (VAL, *) SNAP_FORMAT
         CASE ('TS_EVERY'); READ (VAL, *) TS_EVERY
         CASE ('SIGMA_W'); READ (VAL, *) SIGMA_W
         CASE ('W0'); READ (VAL, *) W0
         CASE ('SEED'); READ (VAL, *) SEED
         CASE ('W_FILE'); W_FILE = VAL
         CASE ('SIGMA_X'); READ (VAL, *) SIGMA_X
         CASE ('SIGMA_Y'); READ (VAL, *) SIGMA_Y
         CASE ('SIGMA_C'); READ (VAL, *) SIGMA_C
         CASE ('D_SHIFT'); READ (VAL, *) D_SHIFT
         CASE ('FINC0'); READ (VAL, *) FINC0
         CASE ('KP'); READ (VAL, *) KP
         CASE ('DEL_C'); READ (VAL, *) DEL_C
         CASE ('DEL_X'); READ (VAL, *) DEL_X
         CASE ('GAM_C'); READ (VAL, *) GAM_C
         CASE ('GAM_X'); READ (VAL, *) GAM_X
         CASE ('ABSORB_BORDER'); READ (VAL, *) ABSORB_BORDER
         CASE ('PUMP_LOCAL_GAMMA'); READ (VAL, *) PUMP_LOCAL_GAMMA
         CASE DEFAULT
            WRITE (*, '(3A)') 'Warning: unknown config key "', TRIM(KEY), '" ignored'
         END SELECT
      END DO
      CLOSE (U)
   END SUBROUTINE READ_CONFIG

   SUBROUTINE ALLOCATE_VARIABLES()
      ALLOCATE (X(NX), Y(NY), KX2(NX), KY2(NY))
      ALLOCATE (W(NX, NY), GAMC(NX, NY))
      ALLOCATE (CPC(NX, NY), CPX(NX, NY), CPC_F(NX, NY), CP_TMP(NX, NY), CPF_TMP(NX, NY))
      ALLOCATE (FINC(NX, NY), EAC(NX, NY), DRV(NX, NY), EKIN(NX, NY))
   END SUBROUTINE ALLOCATE_VARIABLES

   SUBROUTINE FREE_VARIABLES()
      DEALLOCATE (X, Y, KX2, KY2, W, GAMC, CPC, CPX, CPC_F, CP_TMP, CPF_TMP)
      DEALLOCATE (FINC, EAC, DRV, EKIN)
   END SUBROUTINE FREE_VARIABLES

   SUBROUTINE INITIALIZE()
      INTEGER :: I
      REAL(DP) :: KX, KY
      DO I = 1, NX
         KX = REAL(MERGE(I - 1, I - 1 - NX, I <= NX2), DP)*TWO_PI/LX
         KX2(I) = KX*KX
         X(I) = -0.5_DP*LX + REAL(I - 1, DP)*DX
      END DO
      DO I = 1, NY
         KY = REAL(MERGE(I - 1, I - 1 - NY, I <= NY2), DP)*TWO_PI/LY
         KY2(I) = KY*KY
         Y(I) = -0.5_DP*LY + REAL(I - 1, DP)*DY
      END DO
      CPC = (0.0_DP, 0.0_DP)
      CPX = (0.0_DP, 0.0_DP)
   END SUBROUTINE INITIALIZE

   SUBROUTINE FFT(CP, CP_F)
      COMPLEX(DP), DIMENSION(:, :), INTENT(INOUT), TARGET, CONTIGUOUS :: CP
      COMPLEX(DP), DIMENSION(:, :), INTENT(INOUT), TARGET, CONTIGUOUS :: CP_F
      CALL FFTW_EXECUTE_DFT(PLANFXY, CP, CP_F)
   END SUBROUTINE FFT

   ! Unnormalised backward transform; callers fold 1/(NX NY) in where needed.
   SUBROUTINE BFT(CP_F, CP)
      COMPLEX(DP), DIMENSION(:, :), INTENT(INOUT), TARGET, CONTIGUOUS :: CP_F
      COMPLEX(DP), DIMENSION(:, :), INTENT(INOUT), TARGET, CONTIGUOUS :: CP
      CALL FFTW_EXECUTE_DFT(PLANBXY, CP_F, CP)
   END SUBROUTINE BFT

   ! Gaussian random field: <W(r1) W(r2)> = W0^2 exp(-|r1-r2|^2/(4 SIGMA_W^2)) in the
   ! continuum. Note: if SIGMA_W < DX the grid truncates the spectrum (see README).
   SUBROUTINE DISORDER()
      INTEGER :: I, J, NSEED, U, IOS
      INTEGER, ALLOCATABLE :: SEEDARR(:)
      REAL(DP) :: U1, U2, Z, W_MEAN, W_STD
      LOGICAL :: HAVE_FILE

      HAVE_FILE = .FALSE.
      IF (LEN_TRIM(W_FILE) > 0) INQUIRE (FILE=TRIM(W_FILE), EXIST=HAVE_FILE)
      IF (HAVE_FILE) THEN
         OPEN (NEWUNIT=U, FILE=TRIM(W_FILE), ACCESS='STREAM', FORM='UNFORMATTED', &
               STATUS='OLD', ACTION='READ', IOSTAT=IOS)
         IF (IOS /= 0) ERROR STOP 'Error: cannot open W_FILE'
         READ (U, IOSTAT=IOS) W
         IF (IOS /= 0) ERROR STOP 'Error: W_FILE size does not match NX*NY'
         CLOSE (U)
         WRITE (*, '(2A)') 'Disorder read from ', TRIM(W_FILE)
         RETURN
      END IF

      IF (SEED > 0) THEN
         CALL RANDOM_SEED(SIZE=NSEED)
         ALLOCATE (SEEDARR(NSEED))
         DO I = 1, NSEED
            SEEDARR(I) = SEED + 37*(I - 1)
         END DO
         CALL RANDOM_SEED(PUT=SEEDARR)
         DEALLOCATE (SEEDARR)
      ELSE
         CALL RANDOM_SEED()
      END IF

      DO J = 1, NY
         DO I = 1, NX
            CALL RANDOM_NUMBER(U1)
            CALL RANDOM_NUMBER(U2)
            Z = SQRT(-2.0_DP*LOG(MAX(U1, TINY(1.0_DP))))*COS(TWO_PI*U2)   ! Box-Muller
            CP_TMP(I, J) = CMPLX(Z, 0.0_DP, KIND=DP)
         END DO
      END DO
      CALL FFT(CP_TMP, CPF_TMP)
      !$OMP PARALLEL DO COLLAPSE(2) PRIVATE(I, J)
      DO J = 1, NY
         DO I = 1, NX
            CPF_TMP(I, J) = CPF_TMP(I, J)*EXP(-0.5_DP*SIGMA_W**2*(KX2(I) + KY2(J)))
         END DO
      END DO
      !$OMP END PARALLEL DO
      CALL BFT(CPF_TMP, CP_TMP)
      W = REAL(CP_TMP, KIND=DP)
      W_MEAN = SUM(W)/REAL(NX, DP)/REAL(NY, DP)
      W = W - W_MEAN
      W_STD = SQRT(SUM(W**2)/REAL(NX, DP)/REAL(NY, DP))
      IF (W_STD > 0.0_DP) W = W*(W0/W_STD)
   END SUBROUTINE DISORDER

   !  F_inc(r) = F0 [ P(x+d,y) e^{+i kp x} H(-(x+d)) + P(x-d,y) e^{-i kp x} H(x-d) ]
   !  P(x,y)   = exp(-x^2/2sx^2 - y^2/2sy^2) - exp(-|x|^3/(2 sc^2) - y^2/2sy^2)
   !  Each beam is kept only on its outer side (Heaviside H). The cubic cut uses sc^2
   !  (not sc^3 as printed in PRB 114, 144501 Eq. B1): with sc = 40, sx = 25, d = 7.5
   !  this gives the 57 l0 peak-to-peak lobe spacing quoted there. FINC0 = max |F_inc|.
   SUBROUTINE FINC_PUMP()
      INTEGER :: I, J
      REAL(DP) :: XP, XM, PMAX
      COMPLEX(DP) :: FLOC
      DO J = 1, NY
         DO I = 1, NX
            XP = X(I) + D_SHIFT
            XM = X(I) - D_SHIFT
            FLOC = (0.0_DP, 0.0_DP)
            IF (XP < 0.0_DP) FLOC = FLOC + PROFILE(XP, Y(J))*EXP(CI*KP*X(I))    ! left beam, +x
            IF (XM >= 0.0_DP) FLOC = FLOC + PROFILE(XM, Y(J))*EXP(-CI*KP*X(I))  ! right beam, -x
            FINC(I, J) = FLOC
         END DO
      END DO
      PMAX = MAXVAL(ABS(FINC))
      IF (PMAX > 0.0_DP) FINC = (FINC/PMAX)*FINC0
   END SUBROUTINE FINC_PUMP

   PURE FUNCTION PROFILE(XX, YY) RESULT(P)
      REAL(DP), INTENT(IN) :: XX, YY
      REAL(DP) :: P
      P = EXP(-0.5_DP*XX**2/SIGMA_X**2 - 0.5_DP*YY**2/SIGMA_Y**2) &
          - EXP(-0.5_DP*ABS(XX)**3/SIGMA_C**2 - 0.5_DP*YY**2/SIGMA_Y**2)
   END FUNCTION PROFILE

   SUBROUTINE SETUP_ABSORB()
      INTEGER :: I, J
      REAL(DP) :: S, MEANV
      GAMC = GAM_C
      IF (ABSORB_BORDER /= 1) RETURN
      S = 0.0_DP
      DO J = 1, NY
         DO I = 1, NX
            S = S + X(I)**SUPER_POW + Y(J)**SUPER_POW
         END DO
      END DO
      MEANV = S/REAL(NX, DP)/REAL(NY, DP)
      DO J = 1, NY
         DO I = 1, NX
            GAMC(I, J) = GAM_C*EXP((X(I)**SUPER_POW + Y(J)**SUPER_POW)/MEANV)
         END DO
      END DO
   END SUBROUTINE SETUP_ABSORB

   ! Precompute all step-independent factors for the splitting with step DT.
   SUBROUTINE SETUP_PROPAGATORS()
      INTEGER :: I, J
      REAL(DP) :: H
      COMPLEX(DP) :: A
      H = 0.5_DP*DT
      !$OMP PARALLEL DO COLLAPSE(2) PRIVATE(I, J, A)
      DO J = 1, NY
         DO I = 1, NX
            A = CMPLX(0.5_DP*GAMC(I, J), DEL_C + W(I, J), KIND=DP)
            EAC(I, J) = EXP(-A*H)
            DRV(I, J) = SQRT(0.5_DP*MERGE(GAMC(I, J), GAM_C, PUMP_LOCAL_GAMMA == 1)) &
                        *FINC(I, J)*(1.0_DP - EAC(I, J))/A
            EKIN(I, J) = EXP(-CI*DT*(KX2(I) + KY2(J)))/(REAL(NX, DP)*REAL(NY, DP))
         END DO
      END DO
      !$OMP END PARALLEL DO
      AMPX = EXP(-0.5_DP*GAM_X*H)
      PHX = EXP(-CI*DEL_X*H)
      IF (GAM_X > 0.0_DP) THEN
         FACNX = (1.0_DP - EXP(-GAM_X*H))/GAM_X
      ELSE
         FACNX = H
      END IF
      RCOS = COS(2.0_DP*H)
      RSIN = SIN(2.0_DP*H)
   END SUBROUTINE SETUP_PROPAGATORS

   ! D(DT/2): exact local diagonal evolution of both fields.
   SUBROUTINE STEP_D(RAMP)
      REAL(DP), INTENT(IN) :: RAMP
      INTEGER :: I, J
      REAL(DP) :: N0
      !$OMP PARALLEL DO COLLAPSE(2) PRIVATE(I, J, N0)
      DO J = 1, NY
         DO I = 1, NX
            CPC(I, J) = EAC(I, J)*CPC(I, J) + RAMP*DRV(I, J)
            N0 = REAL(CPX(I, J))**2 + AIMAG(CPX(I, J))**2
            CPX(I, J) = AMPX*PHX*CPX(I, J)*EXP(-CI*N0*FACNX)
         END DO
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE STEP_D

   ! R(DT/2): i d/dt (C, X) = -2 (X, C)  =>  exact rotation.
   SUBROUTINE STEP_R()
      INTEGER :: I, J
      COMPLEX(DP) :: C0, X0
      !$OMP PARALLEL DO COLLAPSE(2) PRIVATE(I, J, C0, X0)
      DO J = 1, NY
         DO I = 1, NX
            C0 = CPC(I, J)
            X0 = CPX(I, J)
            CPC(I, J) = RCOS*C0 + CI*RSIN*X0
            CPX(I, J) = RCOS*X0 + CI*RSIN*C0
         END DO
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE STEP_R

   ! K(DT): photon kinetic term in Fourier space (normalisation folded into EKIN).
   SUBROUTINE STEP_K()
      INTEGER :: I, J
      CALL FFT(CPC, CPC_F)
      !$OMP PARALLEL DO COLLAPSE(2) PRIVATE(I, J)
      DO J = 1, NY
         DO I = 1, NX
            CPC_F(I, J) = CPC_F(I, J)*EKIN(I, J)
         END DO
      END DO
      !$OMP END PARALLEL DO
      CALL BFT(CPC_F, CPC)
   END SUBROUTINE STEP_K

   SUBROUTINE WRITE_ASCII(FNAME, U2)
      CHARACTER(LEN=*), INTENT(IN) :: FNAME
      REAL(DP), DIMENSION(:, :), INTENT(IN) :: U2
      INTEGER :: U, I
      OPEN (NEWUNIT=U, FILE=FNAME, STATUS='REPLACE', ACTION='WRITE')
      DO I = 1, NX
         WRITE (U, '(*(ES17.8E3))') U2(I, :)
      END DO
      CLOSE (U)
   END SUBROUTINE WRITE_ASCII

   SUBROUTINE WRITE_BINARY(FNAME, CP)
      CHARACTER(LEN=*), INTENT(IN) :: FNAME
      COMPLEX(DP), DIMENSION(:, :), INTENT(IN) :: CP
      INTEGER :: U
      OPEN (NEWUNIT=U, FILE=FNAME, ACCESS='STREAM', FORM='UNFORMATTED', STATUS='REPLACE', &
            ACTION='WRITE')
      WRITE (U) CP
      CLOSE (U)
   END SUBROUTINE WRITE_BINARY

   SUBROUTINE WRITE_SNAPSHOT(ISNAP)
      INTEGER, INTENT(IN) :: ISNAP
      CHARACTER(LEN=64) :: FN
      IF (SNAP_FORMAT == 1) THEN
         WRITE (FN, '(A,I4.4,A)') 'dyn/psiC-', ISNAP, '.bin'
         CALL WRITE_BINARY(TRIM(FN), CPC)
      ELSE
         WRITE (FN, '(A,I3.3,A)') 'dyn/re2d-dyn-', ISNAP, '.txt'
         CALL WRITE_ASCII(TRIM(FN), ABS(CPC)**2)
         WRITE (FN, '(A,I3.3,A)') 'phase/re2d-phase-', ISNAP, '.txt'
         CALL WRITE_ASCII(TRIM(FN), ATAN2(AIMAG(CPC), REAL(CPC)))
      END IF
   END SUBROUTINE WRITE_SNAPSHOT

   SUBROUTINE WRITE_TIMESERIES(U, T)
      INTEGER, INTENT(IN) :: U
      REAL(DP), INTENT(IN) :: T
      REAL(DP) :: NC, NXX
      NC = SUM(ABS(CPC)**2)*DX*DY
      NXX = SUM(ABS(CPX)**2)*DX*DY
      WRITE (U, '(F12.4,4ES18.9E3)') T, NC, NXX, ABS(CPC(NX2 + 1, NY2 + 1))**2, &
         ABS(CPX(NX2 + 1, NY2 + 1))**2
   END SUBROUTINE WRITE_TIMESERIES

END MODULE ODGPE_ROUTINES

!##########################################################################################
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
