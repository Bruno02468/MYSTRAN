! SPDX-License-Identifier: MIT
MODULE AMGCL_ADAPTERS

   USE ISO_C_BINDING, ONLY : C_INT, C_INT64_T, C_DOUBLE, C_PTR, C_NULL_PTR, C_LOC
   USE PENTIUM_II_KIND, ONLY : LONG, DOUBLE, SPARSE_INDEX
   USE PARAMS, ONLY : AMG_SGS, AMG_SPAI0, AMG_AUTO

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: AMG_SETUP_KLL, AMG_SOLVE_KLL, AMG_FREE, AMG_BUILD_BASIS, AMG_CLASSIFY_ELEMENTS

   ! Retain only the first higher-order element type found in LINK0, before
   ! ETYPE is deallocated. NONE means no listed higher-order type was found.
   CHARACTER(8) :: AMG_HIGHER_ORDER_TYPE = 'UNKNOWN'

   ! Keep these status values in sync with enum mys_amg_status in amgcl_bridge.h.
   INTEGER(LONG), PARAMETER :: AMG_SETUP_FAILED = 3, AMG_BREAKDOWN = 5, AMG_NO_CONVERGENCE = 6
   INTEGER(LONG), PARAMETER :: AMG_BAD_RESIDUAL = 7, AMG_BAD_PRECONDITIONED_PRODUCT = 8, AMG_NONPOSITIVE_CURVATURE = 9

   TYPE, BIND(C) :: AMG_INFO
      INTEGER(C_INT) :: ITERATIONS, MODES, SMOOTHER, THREADS
      INTEGER(C_INT64_T) :: HIERARCHY_BYTES
      REAL(C_DOUBLE) :: SETUP_SECONDS, SOLVE_SECONDS, SCALED_RESIDUAL, BACKWARD_ERROR, COMPONENTWISE_ERROR
   END TYPE AMG_INFO

   TYPE(C_PTR) :: AMG_HANDLE = C_NULL_PTR

   INTERFACE
      FUNCTION AMG_SETUP_C ( N, NNZ, AP, AI, AX, NMODES, BASIS, THREADS, TOL, MAXITER, SMOOTHER, HANDLE, STATS ) &
         BIND(C, NAME='mys_amg_setup') RESULT(STATUS)
         IMPORT :: C_INT, C_DOUBLE, C_PTR, AMG_INFO, SPARSE_INDEX
         INTEGER(C_INT), VALUE :: N, NMODES, THREADS, MAXITER, SMOOTHER
         INTEGER(SPARSE_INDEX), VALUE :: NNZ
         INTEGER(SPARSE_INDEX), INTENT(IN) :: AP(*)
         INTEGER(C_INT), INTENT(IN) :: AI(*)
         REAL(C_DOUBLE), INTENT(IN) :: AX(*)
         TYPE(C_PTR), VALUE :: BASIS
         REAL(C_DOUBLE), VALUE :: TOL
         TYPE(C_PTR), INTENT(OUT) :: HANDLE
         TYPE(AMG_INFO), INTENT(OUT) :: STATS
         INTEGER(C_INT) :: STATUS
      END FUNCTION AMG_SETUP_C

      FUNCTION AMG_SOLVE_C ( HANDLE, AP, AI, AX, RHS, STATS ) BIND(C, NAME='mys_amg_solve') RESULT(STATUS)
         IMPORT :: C_INT, C_DOUBLE, C_PTR, AMG_INFO, SPARSE_INDEX
         TYPE(C_PTR), VALUE :: HANDLE
         INTEGER(SPARSE_INDEX), INTENT(IN) :: AP(*)
         INTEGER(C_INT), INTENT(IN) :: AI(*)
         REAL(C_DOUBLE), INTENT(IN) :: AX(*)
         REAL(C_DOUBLE), INTENT(INOUT) :: RHS(*)
         TYPE(AMG_INFO), INTENT(OUT) :: STATS
         INTEGER(C_INT) :: STATUS
      END FUNCTION AMG_SOLVE_C

      SUBROUTINE AMG_FREE_C ( HANDLE ) BIND(C, NAME='mys_amg_free')
         IMPORT :: C_PTR
         TYPE(C_PTR), INTENT(INOUT) :: HANDLE
      END SUBROUTINE AMG_FREE_C
   END INTERFACE

CONTAINS

   SUBROUTINE AMG_CLASSIFY_ELEMENTS
      USE MODEL_STUF, ONLY : ETYPE
      USE SCONTR, ONLY : NELE

      INTEGER(LONG) :: I

      AMG_HIGHER_ORDER_TYPE = 'UNKNOWN'
      IF (.NOT. ALLOCATED(ETYPE)) RETURN
      IF (NELE < 0 .OR. NELE > SIZE(ETYPE)) RETURN

      AMG_HIGHER_ORDER_TYPE = 'NONE'
      DO I=1,NELE
         SELECT CASE (ETYPE(I))
         CASE ('TETRA10', 'PENTA15', 'HEXA20', 'TRIA6', 'QUAD8')
            AMG_HIGHER_ORDER_TYPE = ETYPE(I)
            RETURN
         END SELECT
      ENDDO
   END SUBROUTINE AMG_CLASSIFY_ELEMENTS

   ! Select SGS for any supported higher-order element or surviving L-set
   ! rotational DOF. Use SPAI0 only when both classifications are available
   ! and neither criterion applies. No unvalidated fraction threshold.
   SUBROUTINE AMG_SELECT_SMOOTHER ( N, REQUESTED, SMOOTHER )
      USE DOF_TABLES, ONLY : TDOFI
      USE DOF_LOOKUP_UTILS, ONLY : TDOF_COL_NUM
      USE SCONTR, ONLY : NDOFG
      USE IOUNT1, ONLY : SC1, F06

      INTEGER(LONG), INTENT(IN) :: N, REQUESTED
      INTEGER(LONG), INTENT(OUT) :: SMOOTHER
      INTEGER(LONG) :: SET_COL, I, ROW, COMP, NACTIVE, NROT

      SMOOTHER = REQUESTED
      IF (REQUESTED /= AMG_AUTO) RETURN

      SMOOTHER = AMG_SGS
      WRITE(SC1,902) TRIM(AMG_HIGHER_ORDER_TYPE)
      WRITE(F06,902) TRIM(AMG_HIGHER_ORDER_TYPE)
      NACTIVE = 0
      NROT = 0
      IF (ALLOCATED(TDOFI)) THEN
         IF (N > 0 .AND. NDOFG > 0 .AND. NDOFG <= SIZE(TDOFI,1)) THEN
            CALL TDOF_COL_NUM ( 'L ', SET_COL )
            IF (SET_COL > 0 .AND. SIZE(TDOFI,2) >= MAX(2, SET_COL)) THEN
               DO I=1,NDOFG
                  ROW = TDOFI(I,SET_COL)
                  IF (ROW <= 0) CYCLE
                  IF (ROW > N) EXIT
                  COMP = TDOFI(I,2)
                  IF (COMP < 0 .OR. COMP > 6) EXIT
                  NACTIVE = NACTIVE + 1
                  IF (COMP >= 4) NROT = NROT + 1
               ENDDO
               IF (I > NDOFG .AND. NACTIVE == N) THEN
                  IF (NROT == 0 .AND. AMG_HIGHER_ORDER_TYPE == 'NONE') SMOOTHER = AMG_SPAI0
                  WRITE(SC1,901) NROT, SMOOTHER
                  WRITE(F06,901) NROT, SMOOTHER
                  RETURN
               ENDIF
            ENDIF
         ENDIF
      ENDIF
      ! Unavailable or incomplete metadata: choose the more robust smoother.
      WRITE(SC1,*) ' AMGCL AUTO: L-SET DOF CLASSIFICATION UNAVAILABLE; SELECTED SGS.'
      WRITE(F06,*) ' AMGCL AUTO: L-SET DOF CLASSIFICATION UNAVAILABLE; SELECTED SGS.'
 901  FORMAT(' AMGCL AUTO: ACTIVE ROTATIONAL L-SET DOFS = ',I0,', SELECTED SMOOTHER (0=SGS, 1=SPAI0) = ',I1)
 902  FORMAT(' AMGCL AUTO: FIRST HIGHER-ORDER ELEMENT TYPE = ',A)
   END SUBROUTINE AMG_SELECT_SMOOTHER

   SUBROUTINE AMG_REPORT_RETRY ( PHASE, STATUS )
      USE IOUNT1, ONLY : SC1, F06, ERR
      USE SCONTR, ONLY : WARN_ERR

      CHARACTER(LEN=*), INTENT(IN) :: PHASE
      INTEGER(LONG), INTENT(IN) :: STATUS

      WARN_ERR = WARN_ERR + 1
      WRITE(SC1,901) PHASE, STATUS
      WRITE(F06,901) PHASE, STATUS
      WRITE(ERR,901) PHASE, STATUS
 901  FORMAT(' AMGCL AUTO: SPAI0 ',A,' FAILED (STATUS ',I0,'); RETRYING WITH SGS.')
   END SUBROUTINE AMG_REPORT_RETRY

   ! The actual smoother is separate from the requested policy, so successful
   ! SGS retries remain selected for every subsequent RHS of this KLL.
   SUBROUTINE AMG_SETUP_KLL ( N, NNZ, AP, AI, AX, TOL, MAXITER, REQUESTED, SMOOTHER, STATUS )
      INTEGER(LONG), INTENT(IN) :: N, MAXITER, REQUESTED
      INTEGER(SPARSE_INDEX), INTENT(IN) :: NNZ, AP(N+1)
      INTEGER(LONG), INTENT(IN) :: AI(NNZ)
      REAL(DOUBLE), INTENT(IN) :: AX(NNZ), TOL
      INTEGER(LONG), INTENT(OUT) :: SMOOTHER, STATUS

      CALL AMG_SELECT_SMOOTHER ( N, REQUESTED, SMOOTHER )
      CALL AMG_SETUP_ONE ( N, NNZ, AP, AI, AX, TOL, MAXITER, SMOOTHER, STATUS )
      ! An AMG construction error may be specific to the smoother. In contrast,
      ! an invalid/unavailable matrix or allocation failure should go direct.
      IF (REQUESTED == AMG_AUTO .AND. SMOOTHER == AMG_SPAI0 .AND. STATUS == AMG_SETUP_FAILED) THEN
         CALL AMG_REPORT_RETRY ( 'SETUP', STATUS )
         SMOOTHER = AMG_SGS
         CALL AMG_SETUP_ONE ( N, NNZ, AP, AI, AX, TOL, MAXITER, SMOOTHER, STATUS )
      ENDIF
   END SUBROUTINE AMG_SETUP_KLL

   SUBROUTINE AMG_SOLVE_KLL ( N, NNZ, AP, AI, AX, TOL, MAXITER, REQUESTED, SMOOTHER, RHS, STATUS )
      INTEGER(LONG), INTENT(IN) :: N, MAXITER, REQUESTED
      INTEGER(SPARSE_INDEX), INTENT(IN) :: NNZ, AP(N+1)
      INTEGER(LONG), INTENT(IN) :: AI(NNZ)
      REAL(DOUBLE), INTENT(IN) :: AX(NNZ), TOL
      INTEGER(LONG), INTENT(INOUT) :: SMOOTHER
      REAL(DOUBLE), INTENT(INOUT) :: RHS(N)
      INTEGER(LONG), INTENT(OUT) :: STATUS

      CALL AMG_SOLVE_ONE ( N, NNZ, AP, AI, AX, RHS, STATUS )
      IF (REQUESTED /= AMG_AUTO .OR. SMOOTHER /= AMG_SPAI0) RETURN

      SELECT CASE (STATUS)
      CASE (AMG_BAD_PRECONDITIONED_PRODUCT, AMG_BREAKDOWN, AMG_NO_CONVERGENCE, AMG_BAD_RESIDUAL)
         ! The bridge leaves RHS unchanged after failure. Free the previous
         ! hierarchy before allocating a new one to avoid overlapping peaks.
         ! A retry is allowed only once: SMOOTHER is now SGS for this KLL.
         CALL AMG_FREE
         CALL AMG_REPORT_RETRY ( 'SOLVE', STATUS )
         SMOOTHER = AMG_SGS
         CALL AMG_SETUP_ONE ( N, NNZ, AP, AI, AX, TOL, MAXITER, SMOOTHER, STATUS )
         IF (STATUS == 0) CALL AMG_SOLVE_ONE ( N, NNZ, AP, AI, AX, RHS, STATUS )
      CASE DEFAULT
         ! Success, nonpositive matrix curvature, invalid input, unavailable
         ! solver and memory errors are not remedied by switching smoothers.
      END SELECT
   END SUBROUTINE AMG_SOLVE_KLL

   SUBROUTINE AMG_SETUP_ONE ( N, NNZ, AP, AI, AX, TOL, MAXITER, SMOOTHER, STATUS )
      USE SCONTR, ONLY : SMP
      USE PARAMS, ONLY : SPARSTOR, AMGRIGID
      USE IOUNT1, ONLY : SC1, ERR, F06

      INTEGER(LONG), INTENT(IN) :: N, MAXITER, SMOOTHER
      INTEGER(SPARSE_INDEX), INTENT(IN) :: NNZ, AP(N+1)
      INTEGER(LONG), INTENT(IN) :: AI(NNZ)
      REAL(DOUBLE), INTENT(IN) :: AX(NNZ), TOL
      INTEGER(LONG), INTENT(OUT) :: STATUS
      REAL(C_DOUBLE), ALLOCATABLE, TARGET :: BASIS(:,:)
      TYPE(C_PTR) :: BASIS_PTR
      INTEGER(LONG) :: NMODES
      TYPE(AMG_INFO) :: STATS

      CALL AMG_FREE
      IF (SPARSTOR /= 'NONSYM') THEN
         STATUS = 2
         WRITE(ERR,*) ' AMGCL requires full sparse storage (PARAM,SPARSTOR,NONSYM).'
         WRITE(F06,*) ' AMGCL requires full sparse storage (PARAM,SPARSTOR,NONSYM).'
         RETURN
      ENDIF

      NMODES = 0
      BASIS_PTR = C_NULL_PTR
#ifdef _STATIC_AMGCL
      IF (AMGRIGID == 'Y') CALL AMG_BUILD_BASIS ( N, BASIS )
      IF (ALLOCATED(BASIS)) THEN
         NMODES = SIZE(BASIS,1)
         BASIS_PTR = C_LOC(BASIS(1,1))
      ENDIF
#endif
      WRITE(SC1,*) ' AMGCL SETUP FOR MATRIX KLL'
      FLUSH(SC1)
      STATUS = AMG_SETUP_C ( N, NNZ, AP, AI, AX, NMODES, BASIS_PTR, SMP, TOL, MAXITER, SMOOTHER, AMG_HANDLE, STATS )
      IF (STATUS == 0) THEN
         WRITE(SC1,901) STATS%MODES, STATS%SMOOTHER, STATS%THREADS, STATS%SETUP_SECONDS, STATS%HIERARCHY_BYTES
         WRITE(F06,901) STATS%MODES, STATS%SMOOTHER, STATS%THREADS, STATS%SETUP_SECONDS, STATS%HIERARCHY_BYTES
      ELSE
         CALL AMG_FREE
         WRITE(SC1,902) 'SETUP', STATUS
         WRITE(ERR,902) 'SETUP', STATUS
         WRITE(F06,902) 'SETUP', STATUS
      ENDIF
 901  FORMAT(' AMGCL: RIGID MODES = ',I1,', SMOOTHER (0=SGS, 1=SPAI0) = ',I1,', THREADS = ',I8, &
             /,' AMGCL: SETUP (S) = ',ES12.4,', HIERARCHY + SCALING BYTES = ',I20)
 902  FORMAT(' AMGCL ',A,' FAILED (STATUS ',I2,')')
   END SUBROUTINE AMG_SETUP_ONE

   SUBROUTINE AMG_SOLVE_ONE ( N, NNZ, AP, AI, AX, RHS, STATUS )
      USE IOUNT1, ONLY : SC1, ERR, F06

      INTEGER(LONG), INTENT(IN) :: N
      INTEGER(SPARSE_INDEX), INTENT(IN) :: NNZ, AP(N+1)
      INTEGER(LONG), INTENT(IN) :: AI(NNZ)
      REAL(DOUBLE), INTENT(IN) :: AX(NNZ)
      REAL(DOUBLE), INTENT(INOUT) :: RHS(N)
      INTEGER(LONG), INTENT(OUT) :: STATUS
      TYPE(AMG_INFO) :: STATS

      STATS = AMG_INFO(0, 0, 0, 0, 0_C_INT64_T, 0.0_C_DOUBLE, 0.0_C_DOUBLE, &
                       0.0_C_DOUBLE, 0.0_C_DOUBLE, 0.0_C_DOUBLE)
      STATUS = AMG_SOLVE_C ( AMG_HANDLE, AP, AI, AX, RHS, STATS )
      WRITE(SC1,901) STATUS, STATS%ITERATIONS, STATS%SOLVE_SECONDS, STATS%SCALED_RESIDUAL, &
                     STATS%BACKWARD_ERROR, STATS%COMPONENTWISE_ERROR
      WRITE(F06,901) STATUS, STATS%ITERATIONS, STATS%SOLVE_SECONDS, STATS%SCALED_RESIDUAL, &
                     STATS%BACKWARD_ERROR, STATS%COMPONENTWISE_ERROR
      IF (STATUS /= 0) THEN
         WRITE(ERR,901) STATUS, STATS%ITERATIONS, STATS%SOLVE_SECONDS, STATS%SCALED_RESIDUAL, &
                        STATS%BACKWARD_ERROR, STATS%COMPONENTWISE_ERROR
      ENDIF
      SELECT CASE (STATUS)
      CASE (AMG_BAD_PRECONDITIONED_PRODUCT)
         WRITE(SC1,*) ' AMGCL: NONPOSITIVE OR NONFINITE PRECONDITIONED RESIDUAL PRODUCT (R^T Z).'
         WRITE(ERR,*) ' AMGCL: NONPOSITIVE OR NONFINITE PRECONDITIONED RESIDUAL PRODUCT (R^T Z).'
         WRITE(F06,*) ' AMGCL: NONPOSITIVE OR NONFINITE PRECONDITIONED RESIDUAL PRODUCT (R^T Z).'
      CASE (AMG_NONPOSITIVE_CURVATURE)
         WRITE(SC1,*) ' AMGCL: NONPOSITIVE SCALED SEARCH-DIRECTION CURVATURE (P^T A P).'
         WRITE(ERR,*) ' AMGCL: NONPOSITIVE SCALED SEARCH-DIRECTION CURVATURE (P^T A P).'
         WRITE(F06,*) ' AMGCL: NONPOSITIVE SCALED SEARCH-DIRECTION CURVATURE (P^T A P).'
      END SELECT
 901  FORMAT(' AMGCL: STATUS = ',I2,', ITERATIONS = ',I8,', SOLVE (S) = ',ES12.4, &
             /,' AMGCL: SCALED RELATIVE RESIDUAL = ',ES12.4,', BACKWARD ERROR = ',ES12.4, &
             /,' AMGCL: COMPONENTWISE BACKWARD ERROR = ',ES12.4)
   END SUBROUTINE AMG_SOLVE_ONE

   SUBROUTINE AMG_FREE
      CALL AMG_FREE_C ( AMG_HANDLE )
   END SUBROUTINE AMG_FREE

   ! Build six rigid-body displacement candidates on independent L-set DOFs.
   ! Missing components are simply omitted. Translation and rotation both
   ! transform from basic to the grid's displacement coordinate system.
   ! Scalar points and unavailable model data use purely algebraic AMG.
   ! BASIS(:,L_ROW) is contiguous, i.e. row-major in the C++ interface.
   SUBROUTINE AMG_BUILD_BASIS ( N, BASIS )
      USE DOF_TABLES, ONLY : TDOFI
      USE DOF_LOOKUP_UTILS, ONLY : TDOF_COL_NUM
      USE MODEL_STUF, ONLY : GRID, GRID_ID, RGRID, CORD, RCORD
      USE SCONTR, ONLY : NCORD, NGRID, NDOFG
      USE VECTOR_GEOMETRY, ONLY : GEN_T0L
      USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY : IEEE_IS_FINITE

      INTEGER(LONG), INTENT(IN) :: N
      REAL(C_DOUBLE), ALLOCATABLE, INTENT(OUT) :: BASIS(:,:)
      INTEGER(LONG) :: SET_COL, I, ROW, COMP, G, LAST_ID, LO, HI, MID, CID, CROW, J, ALLOC_STATUS
      REAL(DOUBLE) :: ORIGIN(3), X(3), MIN_X(3), MAX_X(3), T0L(3,3), RB(6,6), THETA, PHI
      LOGICAL, ALLOCATABLE :: SEEN(:)

      IF (N <= 0) RETURN
      IF (.NOT. ALLOCATED(TDOFI) .OR. .NOT. ALLOCATED(GRID) .OR. .NOT. ALLOCATED(GRID_ID) .OR. &
          .NOT. ALLOCATED(RGRID)) RETURN
      IF (NGRID <= 0 .OR. NDOFG <= 0) RETURN
      IF (NGRID > SIZE(GRID,1) .OR. NGRID > SIZE(RGRID,1) .OR. NGRID > SIZE(GRID_ID)) RETURN
      IF (NDOFG > SIZE(TDOFI,1) .OR. SIZE(GRID,2) < 6 .OR. SIZE(RGRID,2) < 3) RETURN
      CALL TDOF_COL_NUM ( 'L ', SET_COL )
      IF (SIZE(TDOFI,2) < SET_COL) RETURN

      MIN_X = HUGE(1.0_DOUBLE)
      MAX_X = -MIN_X
      DO G=1,NGRID
         IF (GRID(G,6) /= 6) CYCLE
         X = RGRID(G,1:3)
         IF (.NOT. ALL(IEEE_IS_FINITE(X))) RETURN
         MIN_X = MIN(MIN_X, X)
         MAX_X = MAX(MAX_X, X)
      ENDDO
      IF (ANY(MIN_X > MAX_X)) RETURN
      ORIGIN = 0.5_DOUBLE*MIN_X + 0.5_DOUBLE*MAX_X

      ALLOCATE ( BASIS(6,N), SEEN(N), STAT=ALLOC_STATUS )
      IF (ALLOC_STATUS /= 0) THEN
         IF (ALLOCATED(BASIS)) DEALLOCATE ( BASIS )
         RETURN
      ENDIF
      SEEN = .FALSE.
      LAST_ID = -1
      G = 0
      DO I=1,NDOFG
         ROW = TDOFI(I,SET_COL)
         IF (ROW <= 0) CYCLE
         COMP = TDOFI(I,2)
         IF (ROW > N .OR. COMP < 1 .OR. COMP > 6) EXIT
         IF (SEEN(ROW)) EXIT
         IF (TDOFI(I,1) /= LAST_ID .OR. G == 0) THEN
            LAST_ID = TDOFI(I,1)
            ! GRID_ID is sorted; DOF ordering may have been changed by GRIDSEQ.
            LO = 1
            HI = NGRID
            G = 0
            DO WHILE (LO <= HI)
               MID = LO + (HI-LO)/2
               IF (GRID_ID(MID) == LAST_ID) THEN
                  G = MID
                  EXIT
               ELSE IF (GRID_ID(MID) < LAST_ID) THEN
                  LO = MID+1
               ELSE
                  HI = MID-1
               ENDIF
            ENDDO
            IF (G == 0) EXIT
            IF (GRID(G,6) /= 6) EXIT
            CID = GRID(G,3)
            T0L = 0.0_DOUBLE
            IF (CID == 0) THEN
               DO J=1,3
                  T0L(J,J) = 1.0_DOUBLE
               ENDDO
            ELSE
               IF (.NOT. ALLOCATED(CORD) .OR. .NOT. ALLOCATED(RCORD)) EXIT
               IF (NCORD > SIZE(CORD,1) .OR. NCORD > SIZE(RCORD,1)) EXIT
               CROW = 0
               DO J=1,NCORD
                  IF (CORD(J,2) == CID) THEN
                     CROW = J
                     EXIT
                  ENDIF
               ENDDO
               IF (CROW == 0) EXIT
               CALL GEN_T0L ( G, CROW, THETA, PHI, T0L )
            ENDIF
            X = RGRID(G,1:3) - ORIGIN
            RB = 0.0_DOUBLE
            DO J=1,6
               RB(J,J) = 1.0_DOUBLE
            ENDDO
            ! u = omega cross (position - origin), theta = omega.
            RB(1,5) = X(3)
            RB(1,6) = -X(2)
            RB(2,4) = -X(3)
            RB(2,6) = X(1)
            RB(3,4) = X(2)
            RB(3,5) = -X(1)
            RB(1:3,:) = MATMUL(TRANSPOSE(T0L), RB(1:3,:))
            RB(4:6,:) = MATMUL(TRANSPOSE(T0L), RB(4:6,:))
            IF (.NOT. ALL(IEEE_IS_FINITE(RB))) EXIT
         ENDIF
         BASIS(:,ROW) = RB(COMP,:)
         SEEN(ROW) = .TRUE.
      ENDDO
      IF (I <= NDOFG .OR. .NOT. ALL(SEEN)) DEALLOCATE ( BASIS )
   END SUBROUTINE AMG_BUILD_BASIS

END MODULE AMGCL_ADAPTERS
