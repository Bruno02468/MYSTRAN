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

! Worker-local one-pass G-set assembly and deterministic row-wise merge.
! The existing serial ESP/EMP remain responsible for requested element debug output.
   MODULE PARALLEL_ELEMENT_ASSEMBLY
   USE PENTIUM_II_KIND, ONLY : BYTE, LONG, DBL_LONG, DOUBLE, SPARSE_INDEX
   USE ELEMENT_WORKSPACE, ONLY : ELEMENT_CONTEXT, SERIAL_ELEMENT, INIT_ELEMENT_CONTEXT
   USE SPARSE_ASSEMBLY, ONLY : SPARSE_ACCUMULATOR, ACCUM_INIT, ACCUM_ADD, ACCUM_MERGE_COUNT
   USE EMG_MOD, ONLY : EMG
   USE ELEMENT_TRANSFORMATIONS, ONLY : ELEM_TRANSFORM_LBG
   USE MASS_MATRIX_FILTER, ONLY : FILTER_ELEM_MASS_MATRIX
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: GET_ASSEMBLY_WORKERS, BUILD_PARALLEL_GSET

   CONTAINS

      INTEGER(LONG) FUNCTION GET_ASSEMBLY_WORKERS () RESULT(NWORKERS)
      USE SCONTR, ONLY : SMP, NELE
      USE MODEL_STUF, ONLY : OELDT
      USE DEBUG_PARAMETERS, ONLY : DEBUG
#ifdef MYSTRAN_SMP_ASSEMBLY
      USE OMP_LIB, ONLY : OMP_GET_THREAD_LIMIT
#endif
      NWORKERS=1
#ifdef MYSTRAN_SMP_ASSEMBLY
! ELDATA and per-contribution debug dumps require original serial ordering.
! DEBUG(10)=11/21/31 only print the final matrices and do not constrain assembly.
      IF (OELDT /= 0) RETURN
      IF (ANY(DEBUG(1:9)/=0) .OR. ANY(DEBUG(11:)/=0)) RETURN
      IF (DEBUG(10)/=0 .AND. DEBUG(10)/=11 .AND. DEBUG(10)/=21 .AND. DEBUG(10)/=31) RETURN
      NWORKERS=MAX(1_LONG,MIN(SMP,NELE,INT(OMP_GET_THREAD_LIMIT(),LONG)))
#endif
      END FUNCTION GET_ASSEMBLY_WORKERS

      SUBROUTINE BUILD_PARALLEL_GSET ( OPT, WHICH, NWORKERS, WORKERS, LENGTHS, NTERM )
      USE SCONTR, ONLY : NELE, NDOFG, FATAL_ERR
      USE IOUNT1, ONLY : ERR, F06, SC1
      USE FILE_LIFECYCLE, ONLY : OUTA_HERE
      USE PROGRESS_COUNTERS, ONLY : COUNTER_INIT, COUNTER_PROGRESS
      USE DOF_NUMBERING, ONLY : TDOF_COL_NUM
      USE MODEL_STUF, ONLY : EOFF
      CHARACTER(BYTE), INTENT(IN) :: OPT(6)
      CHARACTER(LEN=*), INTENT(IN) :: WHICH
      INTEGER(LONG), INTENT(IN) :: NWORKERS
      TYPE(SPARSE_ACCUMULATOR), ALLOCATABLE, INTENT(OUT) :: WORKERS(:)
      INTEGER(LONG), ALLOCATABLE, INTENT(OUT) :: LENGTHS(:)
      INTEGER(SPARSE_INDEX), INTENT(OUT) :: NTERM
      INTEGER(BYTE), ALLOCATABLE :: RETRY(:)
      INTEGER(LONG), ALLOCATABLE :: STATUS(:)
      INTEGER(LONG) :: W, I, FIRST, LAST, IERR, GCOL, NRETRY, DONE
      INTEGER(LONG) :: IERROR
      CHARACTER, PARAMETER :: CR13=CHAR(13)

      ALLOCATE(WORKERS(NWORKERS), LENGTHS(NDOFG), RETRY(NELE), STATUS(NWORKERS), STAT=IERR)
      IF (IERR/=0) THEN
         WRITE(ERR,'(A,I0)') ' *ERROR: Cannot allocate parallel assembly workspace, STAT=',IERR
         WRITE(F06,'(A,I0)') ' *ERROR: Cannot allocate parallel assembly workspace, STAT=',IERR
         FATAL_ERR=FATAL_ERR+1
         CALL OUTA_HERE('Y')
      ENDIF
      RETRY=0
      STATUS=0
      DONE=0
      CALL TDOF_COL_NUM('G ',GCOL)
      WRITE(SC1,'(A,I0,A,A)') '     SMP assembly: ',NWORKERS,' partitions for ',WHICH
      WRITE(F06,'(A,I0,A,A)') '     SMP assembly: ',NWORKERS,' partitions for ',WHICH
      CALL COUNTER_INIT('     Assembling element matrices: ',NELE)

! Each partition always owns the same contiguous elements, irrespective of the actual OpenMP team size.
! In particular, no BLAS thread ID or runtime scheduling order determines the addition order.
      !$OMP PARALLEL DO DEFAULT(NONE) NUM_THREADS(NWORKERS) SCHEDULE(STATIC) &
      !$OMP& SHARED(OPT,WHICH,NWORKERS,WORKERS,RETRY,STATUS,GCOL,DONE) PRIVATE(W)
      DO W=1,NWORKERS
         CALL PROCESS_PARTITION(OPT,WHICH,W,NWORKERS,GCOL,WORKERS(W),RETRY,STATUS(W),DONE)
      ENDDO
      !$OMP END PARALLEL DO

      IF (ANY(STATUS/=0)) THEN
         WRITE(ERR,'(A)') ' *ERROR: Cannot allocate a private element workspace'
         WRITE(F06,'(A)') ' *ERROR: Cannot allocate a private element workspace'
         FATAL_ERR=FATAL_ERR+1
         CALL OUTA_HERE('Y')
      ENDIF
      CALL COUNTER_PROGRESS(NELE)
      WRITE(SC1,*) CR13

! Revisit only deferred elements, after all workers have joined. No partial matrix from
! a failed attempt has been inserted. Replaying in element order preserves diagnostic order.
      NRETRY=COUNT(RETRY/=0,KIND=LONG)
      IF (NRETRY>0) THEN
         WRITE(SC1,'(A,I0)') '     Serial element retries: ',NRETRY
         WRITE(F06,'(A,I0)') '     Serial element retries: ',NRETRY
         IERROR=0
         DO W=1,NWORKERS
            CALL PARTITION_BOUNDS(W,NWORKERS,FIRST,LAST)
            DO I=FIRST,LAST
               IF (RETRY(I)==0) CYCLE
               CALL GENERATE_ELEMENT(SERIAL_ELEMENT,I,OPT,WHICH,GCOL,WORKERS(W),IERR)
               IERROR=IERROR+IERR
               IF (IERR/=0) CYCLE
               IF (SERIAL_ELEMENT%CAN_ELEM_TYPE_OFFSET=='Y') EOFF(I)=SERIAL_ELEMENT%HAS_OFFSET
            ENDDO
         ENDDO
         IF (IERROR/=0) THEN
            WRITE(ERR,'(A,I0,A)') ' *ERROR: ',IERROR,' element generation errors in serial retries'
            WRITE(F06,'(A,I0,A)') ' *ERROR: ',IERROR,' element generation errors in serial retries'
            FATAL_ERR=FATAL_ERR+1
            CALL OUTA_HERE('Y')
         ENDIF
      ENDIF
      DEALLOCATE(RETRY,STATUS)
      CALL ACCUM_MERGE_COUNT(WORKERS,LENGTHS,NTERM,NWORKERS)
      END SUBROUTINE BUILD_PARALLEL_GSET

      RECURSIVE SUBROUTINE PARTITION_BOUNDS ( W,NWORKERS,FIRST,LAST )
      USE SCONTR, ONLY : NELE
      INTEGER(LONG), INTENT(IN) :: W,NWORKERS
      INTEGER(LONG), INTENT(OUT) :: FIRST,LAST
      FIRST=1+INT(INT(W-1,DBL_LONG)*INT(NELE,DBL_LONG)/NWORKERS,LONG)
      LAST=INT(INT(W,DBL_LONG)*INT(NELE,DBL_LONG)/NWORKERS,LONG)
      END SUBROUTINE PARTITION_BOUNDS

      RECURSIVE SUBROUTINE PROCESS_PARTITION ( OPT,WHICH,W,NWORKERS,GCOL,ACCUM,RETRY,STATUS,DONE )
      USE SCONTR, ONLY : NDOFG
      USE MODEL_STUF, ONLY : EOFF
      USE PROGRESS_COUNTERS, ONLY : COUNTER_PROGRESS
      CHARACTER(BYTE), INTENT(IN) :: OPT(6)
      CHARACTER(LEN=*), INTENT(IN) :: WHICH
      INTEGER(LONG), INTENT(IN) :: W,NWORKERS,GCOL
      TYPE(SPARSE_ACCUMULATOR), INTENT(INOUT) :: ACCUM
      INTEGER(BYTE), INTENT(INOUT) :: RETRY(:)
      INTEGER(LONG), INTENT(OUT) :: STATUS
      INTEGER(LONG), INTENT(INOUT) :: DONE
      TYPE(ELEMENT_CONTEXT) :: CTX
      INTEGER(LONG) :: FIRST,LAST,I,IERR,BATCH

      CALL INIT_ELEMENT_CONTEXT(CTX,.TRUE.,STATUS)
      IF (STATUS/=0) RETURN
      CALL ACCUM_INIT(ACCUM,NDOFG)
      CALL PARTITION_BOUNDS(W,NWORKERS,FIRST,LAST)
      BATCH=0
      DO I=FIRST,LAST
         CALL GENERATE_ELEMENT(CTX,I,OPT,WHICH,GCOL,ACCUM,IERR)
         IF (CTX%REQUIRES_SERIAL .OR. IERR/=0) THEN
            RETRY(I)=1
         ELSE
! Each element is owned by precisely one partition. The only published model field
! is its own offset flag, which is needed by the existing restart/output workflow.
            IF (CTX%CAN_ELEM_TYPE_OFFSET=='Y') EOFF(I)=CTX%HAS_OFFSET
         ENDIF
         BATCH=BATCH+1
         IF (BATCH>=1024 .AND. I<LAST) THEN
            !$OMP CRITICAL (MYSTRAN_ASSEMBLY_PROGRESS)
            DONE=DONE+BATCH
            CALL COUNTER_PROGRESS(DONE)
            !$OMP END CRITICAL (MYSTRAN_ASSEMBLY_PROGRESS)
            BATCH=0
         ENDIF
      ENDDO
      !$OMP CRITICAL (MYSTRAN_ASSEMBLY_PROGRESS)
      DONE=DONE+BATCH
      !$OMP END CRITICAL (MYSTRAN_ASSEMBLY_PROGRESS)
      END SUBROUTINE PROCESS_PARTITION

      RECURSIVE SUBROUTINE GENERATE_ELEMENT ( CTX,I,OPT,WHICH,GCOL,ACCUM,IERR )
      USE SCONTR, ONLY : MELDOF,NGRID,NDOFG
      USE MODEL_STUF, ONLY : GRID_ID
      USE DOF_ARRAY_INDEXING, ONLY : GET_ARRAY_ROW_NUM,GET_GRID_NUM_COMPS
      USE DOF_TABLES, ONLY : TDOF,TDOF_ROW_START
      USE PARAMS, ONLY : SPARSTOR,EPSIL
      USE CONSTANTS_1, ONLY : ZERO
      TYPE(ELEMENT_CONTEXT), TARGET, INTENT(INOUT) :: CTX
      INTEGER(LONG), INTENT(IN) :: I,GCOL
      CHARACTER(BYTE), INTENT(IN) :: OPT(6)
      CHARACTER(LEN=*), INTENT(IN) :: WHICH
      TYPE(SPARSE_ACCUMULATOR), INTENT(INOUT) :: ACCUM
      INTEGER(LONG), INTENT(OUT) :: IERR
      INTEGER(LONG) :: EDOF(MELDOF), N, J,K,G,NUM_COMPS,ROWSTART,ROW,COL,KSTART
      INTEGER(SPARSE_INDEX) :: POS
      REAL(DOUBLE) :: VALUE,TERM_SUM
      REAL(DOUBLE), POINTER :: MATRIX(:,:)
      CHARACTER(BYTE) :: WRITE_WARN
      CHARACTER(3) :: CALLER

      IERR=0
      CTX%WRT_BUG=0
      CTX%NUM_EMG_FATAL_ERRS=0
      CTX%PLY_NUM=0
      WRITE_WARN='N'
      CALLER='EMP'
      IF (WHICH/='ME') THEN
         WRITE_WARN='Y'
         CALLER='ESP'
      ENDIF
      CALL EMG(CTX,I,OPT,WRITE_WARN,CALLER,'N')
      IERR=CTX%NUM_EMG_FATAL_ERRS
      IF (CTX%REQUIRES_SERIAL .OR. IERR/=0) RETURN

      N=0
      DO J=1,CTX%ELGP
         CALL GET_ARRAY_ROW_NUM('GRID_ID','GSET_ASSEMBLY',NGRID,GRID_ID,CTX%AGRID(J),G)
         ROWSTART=TDOF_ROW_START(G)
         CALL GET_GRID_NUM_COMPS(G,NUM_COMPS,'GSET_ASSEMBLY')
         DO K=1,NUM_COMPS
            IF (N>=MELDOF) THEN
               IERR=1
               RETURN
            ENDIF
            N=N+1
            EDOF(N)=TDOF(ROWSTART+K-1,GCOL)
         ENDDO
      ENDDO
      IF (N/=CTX%ELDOF .OR. ANY(EDOF(1:N)<1) .OR. ANY(EDOF(1:N)>NDOFG)) THEN
         IERR=1
         RETURN
      ENDIF

      IF (CTX%TYPE(1:4)/='ELAS' .AND. CTX%TYPE/='USERIN  ') CALL ELEM_TRANSFORM_LBG(CTX,WHICH)
      IERR=CTX%NUM_EMG_FATAL_ERRS
      IF (CTX%REQUIRES_SERIAL .OR. IERR/=0) RETURN
      SELECT CASE(WHICH)
      CASE('ME')
         CALL FILTER_ELEM_MASS_MATRIX(CTX)
         MATRIX=>CTX%ME
      CASE('KED')
         MATRIX=>CTX%KED
      CASE DEFAULT
         MATRIX=>CTX%KE
      END SELECT
      IF (CTX%REQUIRES_SERIAL) RETURN

! No diagnostic or model operation follows insertion, so a deferred element cannot leave
! a partial contribution in the accumulator.
      DO J=1,N
         KSTART=1
         IF (SPARSTOR=='SYM') KSTART=J
         DO K=KSTART,N
            VALUE=MATRIX(J,K)
            IF (WHICH=='ME') THEN
               IF (VALUE==ZERO) CYCLE
            ELSE
               IF (ABS(VALUE)<EPSIL(1)) CYCLE
            ENDIF
            ROW=EDOF(J)
            COL=EDOF(K)
            IF (SPARSTOR=='SYM') THEN
               ROW=MIN(EDOF(J),EDOF(K))
               COL=MAX(EDOF(J),EDOF(K))
            ENDIF
            CALL ACCUM_ADD(ACCUM,ROW,COL,VALUE,POS,TERM_SUM)
         ENDDO
      ENDDO
      END SUBROUTINE GENERATE_ELEMENT

   END MODULE PARALLEL_ELEMENT_ASSEMBLY
