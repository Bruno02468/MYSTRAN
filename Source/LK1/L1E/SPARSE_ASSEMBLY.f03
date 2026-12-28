! ##################################################################################################################################
! Begin MIT license text.
! _______________________________________________________________________________________________________

! Copyright 2022 Dr William R Case, Jr (mystransolver@gmail.com)

! Permission is hereby granted, free of charge, to any person obtaining a copy of this software and
! associated documentation files (the "Software"), to deal in the Software without restriction, including
! without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to
! the following conditions:

! The above copyright notice and this permission notice shall be included in all copies or substantial
! portions of the Software and documentation.

! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
! OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
! THE SOFTWARE.
! _______________________________________________________________________________________________________

! End MIT license text.

   MODULE SPARSE_ASSEMBLY

! Dynamically assembled sparse matrix. Each row has a sorted list of unique columns and their accumulated values.
! Rows of similar capacity share a pool (arrays of columns and values, not one allocation per row). On growing a row,
! move it to the next size class, then recycle its old slot by moving the last row in that pool into it. Pools grow
! geometrically and shrink with hysteresis. Only the final matrix is in CRS; no symbolic element pass is required.

   USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE, DBL_LONG, SPARSE_INDEX
   USE CONSTANTS_1, ONLY           :  ZERO

   IMPLICIT NONE

   PRIVATE
   PUBLIC :: SPARSE_ACCUMULATOR, ACCUM_INIT, ACCUM_ADD, ACCUM_NTERM, ACCUM_FILL, ACCUM_FREE, COMPACT_CSR

! Capacities are 4, 8, ..., 2**31 (row lengths and column numbers are still LONG). Pool offsets can exceed the
! logical nonzero count because of spare capacity, so use DBL_LONG for them even in a narrow CRS build.
   INTEGER(LONG), PARAMETER :: NCLASSES = 30, MIN_SLOTS = 64

   TYPE ROW_POOL
      INTEGER(LONG)              :: USED = 0
      INTEGER(LONG), ALLOCATABLE :: OWNER(:)  ! Global row number for each occupied pool slot
      INTEGER(LONG), ALLOCATABLE :: COL(:)
      REAL(DOUBLE), ALLOCATABLE  :: VAL(:)
   END TYPE ROW_POOL

   TYPE SPARSE_ACCUMULATOR
      PRIVATE
      INTEGER(LONG)               :: NROWS = 0
      INTEGER(SPARSE_INDEX)       :: NTERM = 0
      INTEGER(LONG), ALLOCATABLE  :: ROW_CLASS(:), ROW_SLOT(:), ROW_COUNT(:)
      TYPE(ROW_POOL)              :: POOL(NCLASSES)
   END TYPE SPARSE_ACCUMULATOR

   CONTAINS

      SUBROUTINE ACCUM_INIT ( A, NROWS )
      TYPE(SPARSE_ACCUMULATOR), INTENT(INOUT) :: A
      INTEGER(LONG), INTENT(IN) :: NROWS
      INTEGER :: IERR

      CALL ACCUM_FREE ( A )
      IF (NROWS < 0 .OR. NROWS == HUGE(NROWS)) CALL ASSEMBLY_FAIL ( 'invalid matrix dimension' )
      ALLOCATE ( A%ROW_CLASS(NROWS), A%ROW_SLOT(NROWS), A%ROW_COUNT(NROWS), STAT=IERR )
      IF (IERR /= 0) CALL ASSEMBLY_FAIL ( 'cannot allocate row descriptors' )
      A%NROWS = NROWS
      A%ROW_CLASS = 0
      A%ROW_SLOT  = 0
      A%ROW_COUNT = 0
      END SUBROUTINE ACCUM_INIT

      INTEGER(DBL_LONG) FUNCTION ROW_WIDTH ( C )
      INTEGER(LONG), INTENT(IN) :: C
      ROW_WIDTH = ISHFT(1_DBL_LONG, C+1)
      END FUNCTION ROW_WIDTH

      INTEGER(DBL_LONG) FUNCTION ROW_START ( C, SLOT )
      INTEGER(LONG), INTENT(IN) :: C, SLOT
      ROW_START = 1_DBL_LONG + INT(SLOT-1,DBL_LONG)*ROW_WIDTH(C)
      END FUNCTION ROW_START

      SUBROUTINE RESIZE_POOL ( P, WIDTH, CAPACITY, COUNTS )
! Resize the backing arrays separately to limit transient memory use. Copy occupied entries only (unused capacity
! is deliberately uninitialised). A pool has no holes among its first USED slots.
      TYPE(ROW_POOL), INTENT(INOUT) :: P
      INTEGER(DBL_LONG), INTENT(IN) :: WIDTH
      INTEGER(LONG), INTENT(IN) :: CAPACITY, COUNTS(:)
      INTEGER(LONG), ALLOCATABLE :: NEW_OWNER(:), NEW_COL(:)
      REAL(DOUBLE), ALLOCATABLE :: NEW_VAL(:)
      INTEGER(DBL_LONG) :: N, FIRST, LAST
      INTEGER(LONG) :: I
      INTEGER :: IERR

      N = WIDTH*INT(CAPACITY,DBL_LONG)
      IF (N > ISHFT(HUGE(N),-3)) CALL ASSEMBLY_FAIL ( 'row pool size overflow' )
      ALLOCATE ( NEW_COL(N), STAT=IERR )
      IF (IERR /= 0) CALL ASSEMBLY_FAIL ( 'cannot grow column pool' )
      DO I=1,P%USED
         FIRST = 1 + INT(I-1,DBL_LONG)*WIDTH
         LAST  = FIRST + COUNTS(P%OWNER(I)) - 1
         NEW_COL(FIRST:LAST) = P%COL(FIRST:LAST)
      ENDDO
      CALL MOVE_ALLOC ( NEW_COL, P%COL )

      ALLOCATE ( NEW_VAL(N), STAT=IERR )
      IF (IERR /= 0) CALL ASSEMBLY_FAIL ( 'cannot grow value pool' )
      DO I=1,P%USED
         FIRST = 1 + INT(I-1,DBL_LONG)*WIDTH
         LAST  = FIRST + COUNTS(P%OWNER(I)) - 1
         NEW_VAL(FIRST:LAST) = P%VAL(FIRST:LAST)
      ENDDO
      CALL MOVE_ALLOC ( NEW_VAL, P%VAL )

      ALLOCATE ( NEW_OWNER(CAPACITY), STAT=IERR )
      IF (IERR /= 0) CALL ASSEMBLY_FAIL ( 'cannot grow row owner pool' )
      IF (P%USED > 0) NEW_OWNER(1:P%USED) = P%OWNER(1:P%USED)
      CALL MOVE_ALLOC ( NEW_OWNER, P%OWNER )
      END SUBROUTINE RESIZE_POOL

      INTEGER(LONG) FUNCTION INITIAL_SLOTS ( C )
      INTEGER(LONG), INTENT(IN) :: C
! Avoid reserving 64 enormous rows for a high-valence grid. Limit the initial capacity to about 4096 entries.
      INITIAL_SLOTS = INT(MIN(INT(MIN_SLOTS,DBL_LONG), MAX(1_DBL_LONG,4096_DBL_LONG/ROW_WIDTH(C))),LONG)
      END FUNCTION INITIAL_SLOTS

      SUBROUTINE RESERVE_SLOT ( A, C, ROW, SLOT )
      TYPE(SPARSE_ACCUMULATOR), INTENT(INOUT) :: A
      INTEGER(LONG), INTENT(IN) :: C, ROW
      INTEGER(LONG), INTENT(OUT) :: SLOT
      INTEGER(LONG) :: CAPACITY, NEW_CAPACITY

      CAPACITY = 0
      IF (ALLOCATED(A%POOL(C)%OWNER)) CAPACITY = SIZE(A%POOL(C)%OWNER)
      IF (A%POOL(C)%USED == CAPACITY) THEN
         NEW_CAPACITY = INT(MIN(INT(A%NROWS,DBL_LONG), MAX(INT(INITIAL_SLOTS(C),DBL_LONG), &
            INT(CAPACITY,DBL_LONG)+MAX(1_DBL_LONG,INT(CAPACITY,DBL_LONG)/2))),LONG)
         IF (NEW_CAPACITY <= CAPACITY) CALL ASSEMBLY_FAIL ( 'row pool capacity exceeded' )
         CALL RESIZE_POOL ( A%POOL(C), ROW_WIDTH(C), NEW_CAPACITY, A%ROW_COUNT )
      ENDIF
      SLOT = A%POOL(C)%USED + 1
      A%POOL(C)%USED = SLOT
      A%POOL(C)%OWNER(SLOT) = ROW
      END SUBROUTINE RESERVE_SLOT

      SUBROUTINE RELEASE_SLOT ( A, C, SLOT )
! Fill the vacated slot with the last row of the same size class, updating that row's descriptor.
      TYPE(SPARSE_ACCUMULATOR), INTENT(INOUT) :: A
      INTEGER(LONG), INTENT(IN) :: C, SLOT
      INTEGER(LONG) :: LAST_SLOT, ROW, N, CAPACITY, NEW_CAPACITY
      INTEGER(DBL_LONG) :: SRC, DST

      LAST_SLOT = A%POOL(C)%USED
      IF (SLOT /= LAST_SLOT) THEN
         ROW = A%POOL(C)%OWNER(LAST_SLOT)
         N   = A%ROW_COUNT(ROW)
         SRC = ROW_START(C,LAST_SLOT)
         DST = ROW_START(C,SLOT)
         A%POOL(C)%COL(DST:DST+N-1) = A%POOL(C)%COL(SRC:SRC+N-1)
         A%POOL(C)%VAL(DST:DST+N-1) = A%POOL(C)%VAL(SRC:SRC+N-1)
         A%POOL(C)%OWNER(SLOT) = ROW
         A%ROW_SLOT(ROW) = SLOT
      ENDIF
      A%POOL(C)%USED = LAST_SLOT - 1

! Release large, mostly empty pools as rows migrate to larger classes. Retain small pools to avoid alloc/free churn.
      CAPACITY = SIZE(A%POOL(C)%OWNER)
      IF (A%POOL(C)%USED == 0 .AND. ROW_WIDTH(C) > 4096) THEN
         CALL FREE_POOL ( A%POOL(C) )
      ELSE IF (A%POOL(C)%USED <= CAPACITY/3 .AND. CAPACITY > INITIAL_SLOTS(C)) THEN
         NEW_CAPACITY = MAX(INITIAL_SLOTS(C), A%POOL(C)%USED + A%POOL(C)%USED/2)
         CALL RESIZE_POOL ( A%POOL(C), ROW_WIDTH(C), NEW_CAPACITY, A%ROW_COUNT )
      ENDIF
      END SUBROUTINE RELEASE_SLOT

      SUBROUTINE ACCUM_ADD ( A, ROW, COL, VALUE, POS, SUM )
! Add one element contribution. Existing entries are found by binary search in the sorted row; only new entries
! require a shift, and that shift is confined to this row. POS is the position within the current row (debug output).
      TYPE(SPARSE_ACCUMULATOR), INTENT(INOUT) :: A
      INTEGER(LONG), INTENT(IN) :: ROW, COL
      REAL(DOUBLE), INTENT(IN) :: VALUE
      INTEGER(SPARSE_INDEX), INTENT(OUT) :: POS
      REAL(DOUBLE), INTENT(OUT) :: SUM
      INTEGER(LONG) :: C, SLOT, N, LO, HI, MID, I, NEW_SLOT
      INTEGER(DBL_LONG) :: FIRST, P, NEW_FIRST

      IF (ROW < 1 .OR. ROW > A%NROWS .OR. COL < 1 .OR. COL > A%NROWS) THEN
         CALL ASSEMBLY_FAIL ( 'row or column outside the G-set' )
      ENDIF

      C = A%ROW_CLASS(ROW)
      SLOT = A%ROW_SLOT(ROW)
      N = A%ROW_COUNT(ROW)
      LO = 1
      HI = N
      IF (C > 0) THEN
         FIRST = ROW_START(C,SLOT)
         DO WHILE (LO <= HI)
            MID = LO + (HI-LO)/2
            P = FIRST + MID - 1
            IF (A%POOL(C)%COL(P) < COL) THEN
               LO = MID + 1
            ELSE IF (A%POOL(C)%COL(P) > COL) THEN
               HI = MID - 1
            ELSE
               SUM = A%POOL(C)%VAL(P) + VALUE
               A%POOL(C)%VAL(P) = SUM
               POS = INT(MID,SPARSE_INDEX)
               RETURN
            ENDIF
         ENDDO
      ENDIF

! A final CRS requires a representable terminal row offset (NTERM+1), not just a representable term count.
      IF (A%NTERM >= HUGE(A%NTERM)-1) CALL ASSEMBLY_FAIL ( 'too many terms for this CRS index kind' )

      IF (C == 0) THEN
         C = 1
         CALL RESERVE_SLOT ( A, C, ROW, SLOT )
      ELSE IF (INT(N,DBL_LONG) == ROW_WIDTH(C)) THEN
         IF (C == NCLASSES) CALL ASSEMBLY_FAIL ( 'row capacity exceeded' )
         CALL RESERVE_SLOT ( A, C+1, ROW, NEW_SLOT )
         NEW_FIRST = ROW_START(C+1,NEW_SLOT)
         A%POOL(C+1)%COL(NEW_FIRST:NEW_FIRST+N-1) = A%POOL(C)%COL(FIRST:FIRST+N-1)
         A%POOL(C+1)%VAL(NEW_FIRST:NEW_FIRST+N-1) = A%POOL(C)%VAL(FIRST:FIRST+N-1)
         CALL RELEASE_SLOT ( A, C, SLOT )
         C = C+1
         SLOT = NEW_SLOT
      ENDIF

      A%ROW_CLASS(ROW) = C
      A%ROW_SLOT(ROW) = SLOT
      FIRST = ROW_START(C,SLOT)
      DO I=N,LO,-1
         P = FIRST + I - 1
         A%POOL(C)%COL(P+1) = A%POOL(C)%COL(P)
         A%POOL(C)%VAL(P+1) = A%POOL(C)%VAL(P)
      ENDDO
      P = FIRST + LO - 1
      SUM = ZERO + VALUE
      A%POOL(C)%COL(P) = COL
      A%POOL(C)%VAL(P) = SUM
      A%ROW_COUNT(ROW) = N+1
      A%NTERM = A%NTERM+1
      POS = INT(LO,SPARSE_INDEX)
      END SUBROUTINE ACCUM_ADD

      INTEGER(SPARSE_INDEX) FUNCTION ACCUM_NTERM ( A )
      TYPE(SPARSE_ACCUMULATOR), INTENT(IN) :: A
      ACCUM_NTERM = A%NTERM
      END FUNCTION ACCUM_NTERM

      SUBROUTINE ACCUM_FILL ( A, IA, JA, VA )
! Convert to sorted, one-based CRS. This consumes the accumulator, releasing each pool after copying its contents.
! Do not prune sums here: existing SPARSE_KGG/SPARSE_KGGD/SPARSE_MGG retain responsibility for that.
      TYPE(SPARSE_ACCUMULATOR), INTENT(INOUT) :: A
      INTEGER(SPARSE_INDEX), INTENT(OUT) :: IA(:)
      INTEGER(LONG), INTENT(OUT) :: JA(:)
      REAL(DOUBLE), INTENT(OUT) :: VA(:)
      INTEGER(LONG) :: ROW, C, SLOT, N
      INTEGER(DBL_LONG) :: FIRST
      INTEGER(SPARSE_INDEX) :: P

      IF (SIZE(IA,KIND=DBL_LONG) /= INT(A%NROWS,DBL_LONG)+1 .OR. &
          SIZE(JA,KIND=DBL_LONG) /= INT(A%NTERM,DBL_LONG) .OR. SIZE(VA,KIND=DBL_LONG) /= INT(A%NTERM,DBL_LONG)) THEN
         CALL ASSEMBLY_FAIL ( 'CRS destination size mismatch' )
      ENDIF
      IA(1) = 1
      DO ROW=1,A%NROWS
         IA(ROW+1) = IA(ROW) + INT(A%ROW_COUNT(ROW),SPARSE_INDEX)
      ENDDO
      DO C=1,NCLASSES
         DO SLOT=1,A%POOL(C)%USED
            ROW = A%POOL(C)%OWNER(SLOT)
            N = A%ROW_COUNT(ROW)
            FIRST = ROW_START(C,SLOT)
            P = IA(ROW)
            JA(P:P+N-1) = A%POOL(C)%COL(FIRST:FIRST+N-1)
            VA(P:P+N-1) = A%POOL(C)%VAL(FIRST:FIRST+N-1)
         ENDDO
         CALL FREE_POOL ( A%POOL(C) )
      ENDDO
      CALL ACCUM_FREE ( A )
      END SUBROUTINE ACCUM_FILL

      SUBROUTINE FREE_POOL ( P )
      TYPE(ROW_POOL), INTENT(INOUT) :: P
      IF (ALLOCATED(P%OWNER)) DEALLOCATE ( P%OWNER )
      IF (ALLOCATED(P%COL)) DEALLOCATE ( P%COL )
      IF (ALLOCATED(P%VAL)) DEALLOCATE ( P%VAL )
      P%USED = 0
      END SUBROUTINE FREE_POOL

      SUBROUTINE ACCUM_FREE ( A )
      TYPE(SPARSE_ACCUMULATOR), INTENT(INOUT) :: A
      INTEGER(LONG) :: C
      DO C=1,NCLASSES
         CALL FREE_POOL ( A%POOL(C) )
      ENDDO
      IF (ALLOCATED(A%ROW_CLASS)) DEALLOCATE ( A%ROW_CLASS )
      IF (ALLOCATED(A%ROW_SLOT)) DEALLOCATE ( A%ROW_SLOT )
      IF (ALLOCATED(A%ROW_COUNT)) DEALLOCATE ( A%ROW_COUNT )
      A%NROWS = 0
      A%NTERM = 0
      END SUBROUTINE ACCUM_FREE

      SUBROUTINE ASSEMBLY_FAIL ( MESSAGE )
      USE IOUNT1, ONLY         : ERR, F06
      USE SCONTR, ONLY         : FATAL_ERR
      USE FILE_LIFECYCLE, ONLY : OUTA_HERE
      CHARACTER(LEN=*), INTENT(IN) :: MESSAGE
      WRITE(ERR,'(A,A)') ' *ERROR: SPARSE_ASSEMBLY: ', MESSAGE
      WRITE(F06,'(A,A)') ' *ERROR: SPARSE_ASSEMBLY: ', MESSAGE
      FATAL_ERR = FATAL_ERR + 1
      CALL OUTA_HERE ( 'Y' )
      END SUBROUTINE ASSEMBLY_FAIL

      LOGICAL FUNCTION DROP_TERM ( VAL, EPS1, ZEROS_ONLY )

! Whether an element or assembled term is left out of a matrix: below EPS1 in magnitude, or exactly zero if ZEROS_ONLY

      USE CONSTANTS_1, ONLY           :  ZERO

      IMPLICIT NONE

      REAL(DOUBLE), INTENT(IN)        :: VAL, EPS1
      LOGICAL     , INTENT(IN)        :: ZEROS_ONLY

      IF (ZEROS_ONLY) THEN
         DROP_TERM = (VAL == ZERO)
      ELSE
         DROP_TERM = (DABS(VAL) < EPS1)
      ENDIF

      END FUNCTION DROP_TERM

! ##################################################################################################################################

      SUBROUTINE COMPACT_CSR ( NAME, IA, JA, VA, EPS1, NZERO, NUM_MAX, CALLING_SUBR, ZEROS_ONLY )

! Removes the terms for which function DROP_TERM is true from CRS arrays in place, then shrinks JA and VA to the retained size.
! NUM_MAX is raised to the largest number of retained terms in a row.

      USE IOUNT1, ONLY                :  ERR, F06
      USE SCONTR, ONLY                :  FATAL_ERR, NDOFG
      USE CONSTANTS_1, ONLY           :  ONEPP6, ZERO
      USE DIAGNOSTICS_MEMORY_REPORTING, ONLY:  ALLOCATED_MEMORY
      USE FILE_LIFECYCLE, ONLY        :  OUTA_HERE

      IMPLICIT NONE

      CHARACTER(LEN=*)     , INTENT(IN)    :: NAME         ! Name of the matrix
      CHARACTER(LEN=*)     , INTENT(IN)    :: CALLING_SUBR ! Name of the calling subr
      INTEGER(SPARSE_INDEX), INTENT(INOUT) :: IA(:)        ! Row offsets
      INTEGER(LONG)        , ALLOCATABLE, INTENT(INOUT) :: JA(:)  ! Col numbers
      REAL(DOUBLE)         , ALLOCATABLE, INTENT(INOUT) :: VA(:)  ! Values
      REAL(DOUBLE)         , INTENT(IN)    :: EPS1         ! A small number to compare real zero
      INTEGER(SPARSE_INDEX), INTENT(OUT)   :: NZERO        ! Number of terms removed
      INTEGER(LONG)        , INTENT(INOUT) :: NUM_MAX      ! Largest number of terms in a row
      LOGICAL, OPTIONAL    , INTENT(IN)    :: ZEROS_ONLY   ! Remove only exact zeros (default .FALSE.)

      LOGICAL                              :: ZONLY
      INTEGER(LONG)                        :: R            ! Row number
      INTEGER(LONG)                        :: IERR         ! STAT of ALLOCATE
      INTEGER(SPARSE_INDEX)                :: P, Q         ! Old and new slots
      INTEGER(SPARSE_INDEX)                :: OLD_START    ! Old start of the current row
      INTEGER(SPARSE_INDEX)                :: NKEEP        ! Number of retained terms
      INTEGER(LONG)        , ALLOCATABLE   :: NEW_JA(:)
      REAL(DOUBLE)         , ALLOCATABLE   :: NEW_VA(:)
      REAL(DOUBLE)                         :: MB, CURRENT_MB

      ZONLY = .FALSE.
      IF (PRESENT(ZEROS_ONLY)) ZONLY = ZEROS_ONLY

      Q = 1
      OLD_START = IA(1)
      DO R=1,NDOFG
         P = OLD_START
         OLD_START = IA(R+1)
         IA(R) = Q
         DO P=P,OLD_START-1
            IF (.NOT. DROP_TERM(VA(P), EPS1, ZONLY)) THEN
               JA(Q) = JA(P)
               VA(Q) = VA(P)
               Q = Q + 1
            ENDIF
         ENDDO
         NUM_MAX = MAX(NUM_MAX, INT(Q - IA(R),LONG))
      ENDDO
      IA(NDOFG+1) = Q
      NKEEP = Q - 1
      NZERO = (OLD_START - 1) - NKEEP

      IF (SIZE(VA,KIND=SPARSE_INDEX) > MAX(NKEEP,1_SPARSE_INDEX)) THEN
         ALLOCATE ( NEW_JA(MAX(NKEEP,1_SPARSE_INDEX)), STAT=IERR )
         IF (IERR /= 0) CALL ALLOC_FAIL
         NEW_JA(1:NKEEP) = JA(1:NKEEP)
         CALL MOVE_ALLOC ( NEW_JA, JA )
         ALLOCATE ( NEW_VA(MAX(NKEEP,1_SPARSE_INDEX)), STAT=IERR )
         IF (IERR /= 0) CALL ALLOC_FAIL
         NEW_VA(1:NKEEP) = VA(1:NKEEP)
         CALL MOVE_ALLOC ( NEW_VA, VA )
         MB = (REAL(STORAGE_SIZE(IA)/8,DOUBLE)*REAL(NDOFG+1,DOUBLE)                                                                &
            +  REAL(STORAGE_SIZE(JA)/8 + STORAGE_SIZE(VA)/8,DOUBLE)*REAL(MAX(NKEEP,1_SPARSE_INDEX),DOUBLE))/ONEPP6
         CALL ALLOCATED_MEMORY ( NAME, ZERO, 'DEALLOC', 'Y', CURRENT_MB, CALLING_SUBR )
         CALL ALLOCATED_MEMORY ( NAME, MB  , 'ALLOC'  , 'Y', CURRENT_MB, CALLING_SUBR )
      ENDIF

      CONTAINS

      SUBROUTINE ALLOC_FAIL
      WRITE(ERR,'(A,A,A,I0,A,A,A,I0,A)') ' *ERROR: CANNOT SHRINK ', NAME, ' TO ', NKEEP, ' TERMS IN ', TRIM(CALLING_SUBR), &
                                        ' (STAT=', IERR, ')'
      WRITE(F06,'(A,A,A,I0,A,A,A,I0,A)') ' *ERROR: CANNOT SHRINK ', NAME, ' TO ', NKEEP, ' TERMS IN ', TRIM(CALLING_SUBR), &
                                        ' (STAT=', IERR, ')'
      FATAL_ERR = FATAL_ERR + 1
      CALL OUTA_HERE ( 'Y' )
      END SUBROUTINE ALLOC_FAIL

      END SUBROUTINE COMPACT_CSR

   END MODULE SPARSE_ASSEMBLY
