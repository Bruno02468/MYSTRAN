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
   PUBLIC :: SPARSE_ACCUMULATOR, ACCUM_INIT, ACCUM_ADD, ACCUM_NTERM, ACCUM_FILL, ACCUM_FREE, COMPACT_CSR, ACCUM_MERGE_COUNT, ACCUM_MERGE_FILL

! Capacities are 4, 8, ..., 2**31 (row lengths and column numbers are still LONG). Pool offsets can exceed the
! logical nonzero count because of spare capacity, so use DBL_LONG for them even in a narrow CRS build.
   INTEGER(LONG), PARAMETER :: NCLASSES = 30, MIN_SLOTS = 64

   TYPE ROW_POOL
      INTEGER(LONG)              :: USED = 0
      INTEGER(LONG), ALLOCATABLE :: OWNER(:)  ! Global row number for each occupied pool slot
      INTEGER(LONG), ALLOCATABLE :: COL(:)
      REAL(DOUBLE), ALLOCATABLE  :: VAL(:)
   END TYPE ROW_POOL

! A worker usually touches only a subset of the model. Allocate row descriptors in pages on demand.
   INTEGER(LONG), PARAMETER :: PAGE_SHIFT = 10, PAGE_SIZE = ISHFT(1_LONG,PAGE_SHIFT)

   TYPE ROW_PAGE
      INTEGER(LONG), ALLOCATABLE :: DESC(:,:) ! class, slot and count, for each row of this page
   END TYPE ROW_PAGE

   TYPE SPARSE_ACCUMULATOR
      PRIVATE
      INTEGER(LONG)               :: NROWS = 0
      INTEGER(SPARSE_INDEX)       :: NTERM = 0
      TYPE(ROW_PAGE), ALLOCATABLE :: ROWS(:)
      TYPE(ROW_POOL)              :: POOL(NCLASSES)
   END TYPE SPARSE_ACCUMULATOR

   CONTAINS

      RECURSIVE SUBROUTINE ACCUM_INIT ( A, NROWS )
      TYPE(SPARSE_ACCUMULATOR), INTENT(INOUT) :: A
      INTEGER(LONG), INTENT(IN) :: NROWS
      INTEGER :: IERR

      CALL ACCUM_FREE ( A )
      IF (NROWS < 0 .OR. NROWS == HUGE(NROWS)) CALL ASSEMBLY_FAIL ( 'invalid matrix dimension' )
      ALLOCATE ( A%ROWS(1+ISHFT(MAX(0_LONG,NROWS-1),-PAGE_SHIFT)), STAT=IERR )
      IF (IERR /= 0) CALL ASSEMBLY_FAIL ( 'cannot allocate row descriptors' )
      A%NROWS = NROWS
      END SUBROUTINE ACCUM_INIT

      PURE INTEGER(LONG) FUNCTION PAGE_OF ( ROW )
      INTEGER(LONG), INTENT(IN) :: ROW
      PAGE_OF = 1 + ISHFT(ROW-1,-PAGE_SHIFT)
      END FUNCTION PAGE_OF

      PURE INTEGER(LONG) FUNCTION OFFSET_OF ( ROW )
      INTEGER(LONG), INTENT(IN) :: ROW
      OFFSET_OF = 1 + IAND(ROW-1,PAGE_SIZE-1)
      END FUNCTION OFFSET_OF

      RECURSIVE SUBROUTINE GET_ROW ( A, ROW, C, SLOT, N )
      TYPE(SPARSE_ACCUMULATOR), INTENT(IN) :: A
      INTEGER(LONG), INTENT(IN) :: ROW
      INTEGER(LONG), INTENT(OUT) :: C, SLOT, N
      INTEGER(LONG) :: P,Q
      P = PAGE_OF(ROW)
      Q = OFFSET_OF(ROW)
      C = 0
      SLOT = 0
      N = 0
      IF (ALLOCATED(A%ROWS(P)%DESC)) THEN
         C = A%ROWS(P)%DESC(1,Q)
         SLOT = A%ROWS(P)%DESC(2,Q)
         N = A%ROWS(P)%DESC(3,Q)
      ENDIF
      END SUBROUTINE GET_ROW

      RECURSIVE INTEGER(LONG) FUNCTION PAGE_COUNT ( ROWS, ROW ) RESULT(N)
      TYPE(ROW_PAGE), INTENT(IN) :: ROWS(:)
      INTEGER(LONG), INTENT(IN) :: ROW
      N = 0
      IF (ALLOCATED(ROWS(PAGE_OF(ROW))%DESC)) N = ROWS(PAGE_OF(ROW))%DESC(3,OFFSET_OF(ROW))
      END FUNCTION PAGE_COUNT

      RECURSIVE INTEGER(DBL_LONG) FUNCTION ROW_WIDTH ( C )
      INTEGER(LONG), INTENT(IN) :: C
      ROW_WIDTH = ISHFT(1_DBL_LONG, C+1)
      END FUNCTION ROW_WIDTH

      RECURSIVE INTEGER(DBL_LONG) FUNCTION ROW_START ( C, SLOT )
      INTEGER(LONG), INTENT(IN) :: C, SLOT
      ROW_START = 1_DBL_LONG + INT(SLOT-1,DBL_LONG)*ROW_WIDTH(C)
      END FUNCTION ROW_START

      RECURSIVE SUBROUTINE RESIZE_POOL ( P, WIDTH, CAPACITY, ROWS )
! Resize the backing arrays separately to limit transient memory use. Copy occupied entries only (unused capacity
! is deliberately uninitialised). A pool has no holes among its first USED slots.
      TYPE(ROW_POOL), INTENT(INOUT) :: P
      INTEGER(DBL_LONG), INTENT(IN) :: WIDTH
      INTEGER(LONG), INTENT(IN) :: CAPACITY
      TYPE(ROW_PAGE), INTENT(IN) :: ROWS(:)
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
         LAST  = FIRST + PAGE_COUNT(ROWS,P%OWNER(I)) - 1
         NEW_COL(FIRST:LAST) = P%COL(FIRST:LAST)
      ENDDO
      CALL MOVE_ALLOC ( NEW_COL, P%COL )

      ALLOCATE ( NEW_VAL(N), STAT=IERR )
      IF (IERR /= 0) CALL ASSEMBLY_FAIL ( 'cannot grow value pool' )
      DO I=1,P%USED
         FIRST = 1 + INT(I-1,DBL_LONG)*WIDTH
         LAST  = FIRST + PAGE_COUNT(ROWS,P%OWNER(I)) - 1
         NEW_VAL(FIRST:LAST) = P%VAL(FIRST:LAST)
      ENDDO
      CALL MOVE_ALLOC ( NEW_VAL, P%VAL )

      ALLOCATE ( NEW_OWNER(CAPACITY), STAT=IERR )
      IF (IERR /= 0) CALL ASSEMBLY_FAIL ( 'cannot grow row owner pool' )
      IF (P%USED > 0) NEW_OWNER(1:P%USED) = P%OWNER(1:P%USED)
      CALL MOVE_ALLOC ( NEW_OWNER, P%OWNER )
      END SUBROUTINE RESIZE_POOL

      RECURSIVE INTEGER(LONG) FUNCTION INITIAL_SLOTS ( C )
      INTEGER(LONG), INTENT(IN) :: C
! Avoid reserving 64 enormous rows for a high-valence grid. Limit the initial capacity to about 4096 entries.
      INITIAL_SLOTS = INT(MIN(INT(MIN_SLOTS,DBL_LONG), MAX(1_DBL_LONG,4096_DBL_LONG/ROW_WIDTH(C))),LONG)
      END FUNCTION INITIAL_SLOTS

      RECURSIVE SUBROUTINE RESERVE_SLOT ( A, C, ROW, SLOT )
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
         CALL RESIZE_POOL ( A%POOL(C), ROW_WIDTH(C), NEW_CAPACITY, A%ROWS )
      ENDIF
      SLOT = A%POOL(C)%USED + 1
      A%POOL(C)%USED = SLOT
      A%POOL(C)%OWNER(SLOT) = ROW
      END SUBROUTINE RESERVE_SLOT

      RECURSIVE SUBROUTINE RELEASE_SLOT ( A, C, SLOT )
! Fill the vacated slot with the last row of the same size class, updating that row's descriptor.
      TYPE(SPARSE_ACCUMULATOR), INTENT(INOUT) :: A
      INTEGER(LONG), INTENT(IN) :: C, SLOT
      INTEGER(LONG) :: LAST_SLOT, ROW, N, CAPACITY, NEW_CAPACITY
      INTEGER(DBL_LONG) :: SRC, DST

      LAST_SLOT = A%POOL(C)%USED
      IF (SLOT /= LAST_SLOT) THEN
         ROW = A%POOL(C)%OWNER(LAST_SLOT)
         N   = PAGE_COUNT(A%ROWS,ROW)
         SRC = ROW_START(C,LAST_SLOT)
         DST = ROW_START(C,SLOT)
         A%POOL(C)%COL(DST:DST+N-1) = A%POOL(C)%COL(SRC:SRC+N-1)
         A%POOL(C)%VAL(DST:DST+N-1) = A%POOL(C)%VAL(SRC:SRC+N-1)
         A%POOL(C)%OWNER(SLOT) = ROW
         A%ROWS(PAGE_OF(ROW))%DESC(2,OFFSET_OF(ROW)) = SLOT
      ENDIF
      A%POOL(C)%USED = LAST_SLOT - 1

! Release large, mostly empty pools as rows migrate to larger classes. Retain small pools to avoid alloc/free churn.
      CAPACITY = SIZE(A%POOL(C)%OWNER)
      IF (A%POOL(C)%USED == 0 .AND. ROW_WIDTH(C) > 4096) THEN
         CALL FREE_POOL ( A%POOL(C) )
      ELSE IF (A%POOL(C)%USED <= CAPACITY/3 .AND. CAPACITY > INITIAL_SLOTS(C)) THEN
         NEW_CAPACITY = MAX(INITIAL_SLOTS(C), A%POOL(C)%USED + A%POOL(C)%USED/2)
         CALL RESIZE_POOL ( A%POOL(C), ROW_WIDTH(C), NEW_CAPACITY, A%ROWS )
      ENDIF
      END SUBROUTINE RELEASE_SLOT

      RECURSIVE SUBROUTINE ACCUM_ADD ( A, ROW, COL, VALUE, POS, SUM )
! Add one element contribution. Existing entries are found by binary search in the sorted row; only new entries
! require a shift, and that shift is confined to this row. POS is the position within the current row (debug output).
      TYPE(SPARSE_ACCUMULATOR), INTENT(INOUT) :: A
      INTEGER(LONG), INTENT(IN) :: ROW, COL
      REAL(DOUBLE), INTENT(IN) :: VALUE
      INTEGER(SPARSE_INDEX), INTENT(OUT) :: POS
      REAL(DOUBLE), INTENT(OUT) :: SUM
      INTEGER(LONG) :: C, SLOT, N, LO, HI, MID, I, NEW_SLOT, PAGE, OFF, IERR
      INTEGER(DBL_LONG) :: FIRST, P, NEW_FIRST

      IF (ROW < 1 .OR. ROW > A%NROWS .OR. COL < 1 .OR. COL > A%NROWS) THEN
         CALL ASSEMBLY_FAIL ( 'row or column outside the G-set' )
      ENDIF

      PAGE = PAGE_OF(ROW)
      OFF = OFFSET_OF(ROW)
      IF (.NOT. ALLOCATED(A%ROWS(PAGE)%DESC)) THEN
         ALLOCATE(A%ROWS(PAGE)%DESC(3,PAGE_SIZE), STAT=IERR)
         IF (IERR /= 0) CALL ASSEMBLY_FAIL ( 'cannot allocate row descriptor page' )
         A%ROWS(PAGE)%DESC = 0
      ENDIF
      C = A%ROWS(PAGE)%DESC(1,OFF)
      SLOT = A%ROWS(PAGE)%DESC(2,OFF)
      N = A%ROWS(PAGE)%DESC(3,OFF)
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

      A%ROWS(PAGE)%DESC(1,OFF) = C
      A%ROWS(PAGE)%DESC(2,OFF) = SLOT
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
      A%ROWS(PAGE)%DESC(3,OFF) = N+1
      A%NTERM = A%NTERM+1
      POS = INT(LO,SPARSE_INDEX)
      END SUBROUTINE ACCUM_ADD

      RECURSIVE INTEGER(SPARSE_INDEX) FUNCTION ACCUM_NTERM ( A )
      TYPE(SPARSE_ACCUMULATOR), INTENT(IN) :: A
      ACCUM_NTERM = A%NTERM
      END FUNCTION ACCUM_NTERM

      RECURSIVE SUBROUTINE ACCUM_FILL ( A, IA, JA, VA )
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
         IA(ROW+1) = IA(ROW) + INT(PAGE_COUNT(A%ROWS,ROW),SPARSE_INDEX)
      ENDDO
      DO C=1,NCLASSES
         DO SLOT=1,A%POOL(C)%USED
            ROW = A%POOL(C)%OWNER(SLOT)
            N = PAGE_COUNT(A%ROWS,ROW)
            FIRST = ROW_START(C,SLOT)
            P = IA(ROW)
            JA(P:P+N-1) = A%POOL(C)%COL(FIRST:FIRST+N-1)
            VA(P:P+N-1) = A%POOL(C)%VAL(FIRST:FIRST+N-1)
         ENDDO
         CALL FREE_POOL ( A%POOL(C) )
      ENDDO
      CALL ACCUM_FREE ( A )
      END SUBROUTINE ACCUM_FILL

! Count unique columns, then fill the final CRS directly, without constructing a second global accumulator.
! Worker IDs define the summation order. For a fixed partition count it is independent of OpenMP scheduling.
      RECURSIVE SUBROUTINE ACCUM_MERGE_COUNT ( A, LENGTHS, NTERM, NTHREADS )
      TYPE(SPARSE_ACCUMULATOR), INTENT(IN) :: A(:)
      INTEGER(LONG), INTENT(OUT) :: LENGTHS(:)
      INTEGER(SPARSE_INDEX), INTENT(OUT) :: NTERM
      INTEGER(LONG), INTENT(IN) :: NTHREADS
      INTEGER(LONG) :: R,N
      INTEGER(DBL_LONG) :: TOTAL

      IF (SIZE(A)==0) CALL ASSEMBLY_FAIL('no accumulators to merge')
      IF (SIZE(LENGTHS)/=A(1)%NROWS) CALL ASSEMBLY_FAIL('merge row count mismatch')
      DO R=1,SIZE(A)
         IF (A(R)%NROWS/=A(1)%NROWS) CALL ASSEMBLY_FAIL('merge dimension mismatch')
      ENDDO
      !$OMP PARALLEL DO DEFAULT(NONE) SHARED(A,LENGTHS,NTHREADS) PRIVATE(R,N) NUM_THREADS(NTHREADS) SCHEDULE(STATIC)
      DO R=1,SIZE(LENGTHS)
         CALL MERGE_ROW ( A, R, N )
         LENGTHS(R) = N
      ENDDO
      !$OMP END PARALLEL DO
      TOTAL = SUM(INT(LENGTHS,DBL_LONG))
      IF (TOTAL >= INT(HUGE(NTERM),DBL_LONG)) CALL ASSEMBLY_FAIL('merged CRS index overflow')
      NTERM = INT(TOTAL,SPARSE_INDEX)
      END SUBROUTINE ACCUM_MERGE_COUNT

      RECURSIVE SUBROUTINE ACCUM_MERGE_FILL ( A, LENGTHS, IA, JA, VA, NTHREADS )
      TYPE(SPARSE_ACCUMULATOR), INTENT(INOUT) :: A(:)
      INTEGER(LONG), INTENT(IN) :: LENGTHS(:), NTHREADS
      INTEGER(SPARSE_INDEX), INTENT(OUT) :: IA(:)
      INTEGER(LONG), INTENT(OUT) :: JA(:)
      REAL(DOUBLE), INTENT(OUT) :: VA(:)
      INTEGER(LONG) :: R,N
      INTEGER(SPARSE_INDEX) :: START, FINISH
      INTEGER(DBL_LONG) :: TOTAL

      TOTAL = SUM(INT(LENGTHS,DBL_LONG))
      IF (SIZE(IA,KIND=DBL_LONG)/=INT(SIZE(LENGTHS),DBL_LONG)+1 .OR. &
          SIZE(JA,KIND=DBL_LONG)/=TOTAL .OR. SIZE(VA,KIND=DBL_LONG)/=TOTAL) &
         CALL ASSEMBLY_FAIL('merged CRS destination size mismatch')
      IA(1) = 1
      DO R=1,SIZE(LENGTHS)
         IA(R+1) = IA(R) + INT(LENGTHS(R),SPARSE_INDEX)
      ENDDO
      !$OMP PARALLEL DO DEFAULT(NONE) SHARED(A,LENGTHS,IA,JA,VA,NTHREADS) PRIVATE(R,N,START,FINISH) &
      !$OMP& NUM_THREADS(NTHREADS) SCHEDULE(STATIC)
      DO R=1,SIZE(LENGTHS)
         IF (LENGTHS(R)==0) CYCLE
         START=IA(R)
         FINISH=IA(R+1)-1
         CALL MERGE_ROW(A,R,N,JA(START:FINISH),VA(START:FINISH))
      ENDDO
      !$OMP END PARALLEL DO
      DO R=1,SIZE(A)
         CALL ACCUM_FREE(A(R))
      ENDDO
      END SUBROUTINE ACCUM_MERGE_FILL

      RECURSIVE SUBROUTINE MERGE_ROW ( A, ROW, NOUT, JA, VA )
      TYPE(SPARSE_ACCUMULATOR), INTENT(IN) :: A(:)
      INTEGER(LONG), INTENT(IN) :: ROW
      INTEGER(LONG), INTENT(OUT) :: NOUT
      INTEGER(LONG), OPTIONAL, INTENT(OUT) :: JA(:)
      REAL(DOUBLE), OPTIONAL, INTENT(OUT) :: VA(:)
      INTEGER(LONG) :: W,C,S,N,NA,K,KEY
      INTEGER(LONG) :: WORKER(SIZE(A)), CLASS(SIZE(A))
      INTEGER(DBL_LONG) :: POS(SIZE(A)), LAST(SIZE(A)), FIRST
      REAL(DOUBLE) :: VALUE

      NA=0
      DO W=1,SIZE(A)
         CALL GET_ROW(A(W),ROW,C,S,N)
         IF (N==0) CYCLE
         NA=NA+1
         WORKER(NA)=W
         CLASS(NA)=C
         POS(NA)=ROW_START(C,S)
         LAST(NA)=POS(NA)+N-1
      ENDDO
      NOUT=0
      IF (NA==0) RETURN
      IF (NA==1) THEN
         W=WORKER(1)
         C=CLASS(1)
         FIRST=POS(1)
         NOUT=INT(LAST(1)-FIRST+1,LONG)
         IF (PRESENT(JA)) THEN
            JA(1:NOUT)=A(W)%POOL(C)%COL(FIRST:LAST(1))
            VA(1:NOUT)=A(W)%POOL(C)%VAL(FIRST:LAST(1))
         ENDIF
         RETURN
      ENDIF

      DO
         KEY=HUGE(KEY)
         DO K=1,NA
            IF (POS(K)>LAST(K)) CYCLE
            W=WORKER(K)
            C=CLASS(K)
            KEY=MIN(KEY,A(W)%POOL(C)%COL(POS(K)))
         ENDDO
! NROWS cannot equal HUGE(LONG), so this sentinel cannot be a valid column.
         IF (KEY==HUGE(KEY)) EXIT
         NOUT=NOUT+1
         VALUE=ZERO
         DO K=1,NA
            IF (POS(K)>LAST(K)) CYCLE
            W=WORKER(K)
            C=CLASS(K)
            IF (A(W)%POOL(C)%COL(POS(K))/=KEY) CYCLE
            IF (PRESENT(VA)) VALUE=VALUE+A(W)%POOL(C)%VAL(POS(K))
            POS(K)=POS(K)+1
         ENDDO
         IF (PRESENT(JA)) THEN
            JA(NOUT)=KEY
            VA(NOUT)=VALUE
         ENDIF
      ENDDO
      END SUBROUTINE MERGE_ROW

      RECURSIVE SUBROUTINE FREE_POOL ( P )
      TYPE(ROW_POOL), INTENT(INOUT) :: P
      IF (ALLOCATED(P%OWNER)) DEALLOCATE ( P%OWNER )
      IF (ALLOCATED(P%COL)) DEALLOCATE ( P%COL )
      IF (ALLOCATED(P%VAL)) DEALLOCATE ( P%VAL )
      P%USED = 0
      END SUBROUTINE FREE_POOL

      RECURSIVE SUBROUTINE ACCUM_FREE ( A )
      TYPE(SPARSE_ACCUMULATOR), INTENT(INOUT) :: A
      INTEGER(LONG) :: C
      DO C=1,NCLASSES
         CALL FREE_POOL ( A%POOL(C) )
      ENDDO
      IF (ALLOCATED(A%ROWS)) DEALLOCATE ( A%ROWS )
      A%NROWS = 0
      A%NTERM = 0
      END SUBROUTINE ACCUM_FREE

      RECURSIVE SUBROUTINE ASSEMBLY_FAIL ( MESSAGE )
      USE IOUNT1, ONLY         : ERR, F06
      USE SCONTR, ONLY         : FATAL_ERR
      USE FILE_LIFECYCLE, ONLY : OUTA_HERE
      CHARACTER(LEN=*), INTENT(IN) :: MESSAGE
      WRITE(ERR,'(A,A)') ' *ERROR: SPARSE_ASSEMBLY: ', MESSAGE
      WRITE(F06,'(A,A)') ' *ERROR: SPARSE_ASSEMBLY: ', MESSAGE
      !$OMP ATOMIC UPDATE
      FATAL_ERR = FATAL_ERR + 1
      CALL OUTA_HERE ( 'Y' )
      END SUBROUTINE ASSEMBLY_FAIL

      RECURSIVE LOGICAL FUNCTION DROP_TERM ( VAL, EPS1, ZEROS_ONLY )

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

      RECURSIVE SUBROUTINE COMPACT_CSR ( NAME, IA, JA, VA, EPS1, NZERO, NUM_MAX, CALLING_SUBR, ZEROS_ONLY )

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

      RECURSIVE SUBROUTINE ALLOC_FAIL
      WRITE(ERR,'(A,A,A,I0,A,A,A,I0,A)') ' *ERROR: CANNOT SHRINK ', NAME, ' TO ', NKEEP, ' TERMS IN ', TRIM(CALLING_SUBR), &
                                        ' (STAT=', IERR, ')'
      WRITE(F06,'(A,A,A,I0,A,A,A,I0,A)') ' *ERROR: CANNOT SHRINK ', NAME, ' TO ', NKEEP, ' TERMS IN ', TRIM(CALLING_SUBR), &
                                        ' (STAT=', IERR, ')'
      !$OMP ATOMIC UPDATE
      FATAL_ERR = FATAL_ERR + 1
      CALL OUTA_HERE ( 'Y' )
      END SUBROUTINE ALLOC_FAIL

      END SUBROUTINE COMPACT_CSR

   END MODULE SPARSE_ASSEMBLY
