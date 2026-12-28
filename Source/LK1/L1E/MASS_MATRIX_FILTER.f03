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

   MODULE MASS_MATRIX_FILTER
   USE PENTIUM_II_KIND, ONLY : LONG, DOUBLE
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: FILTER_ELEM_MASS_MATRIX, FILTER_MASS_MATRIX, MASS_DOF_TRAN, MASS_DOF_ROT

! DOF types used by subr FILTER_MASS_MATRIX. Each type has its own scale for the diagonal test since the types have different units.

   INTEGER(LONG), PARAMETER        :: MASS_DOF_TRAN    = 1 ! Translational DOF (components 1-3 of a physical grid)
   INTEGER(LONG), PARAMETER        :: MASS_DOF_ROT     = 2 ! Rotational DOF (components 4-6 of a physical grid)
   INTEGER(LONG), PARAMETER        :: MASS_DOF_SCALAR  = 3 ! Scalar point DOF
   INTEGER(LONG), PARAMETER        :: MASS_DOF_NTYPES  = 3 ! Number of DOF types

! Terms in element and CONM2 mass matrices smaller than MASS_FILTER_TOL relative to their diagonal terms are treated as roundoff
! (see subr FILTER_MASS_MATRIX). The factor allows for several ulps of roundoff from coordinate transformations.
! The machine precision is used directly (EPSILON(1.0D0) is the same as LAPACK DLAMCH('P'), the default for EPSIL(1)) rather than
! EPSIL(1), so that a small PARAM EPSIL 1 (used to keep tiny terms elsewhere) does not disable this filter.

   REAL(DOUBLE), PARAMETER         :: MASS_FILTER_FAC  = 100.0D0
   REAL(DOUBLE), PARAMETER         :: MASS_FILTER_TOL  = MASS_FILTER_FAC*EPSILON(1.0D0)

   CONTAINS

      RECURSIVE SUBROUTINE FILTER_ELEM_MASS_MATRIX ( CTX )
      USE ELEMENT_WORKSPACE, ONLY : ELEMENT_CONTEXT

! Removes roundoff-level terms from the current element mass matrix ME (after it has been transformed to global coords) using subr
! FILTER_MASS_MATRIX before assembling into MGGE.

! ELAS and USERIN elements are not transformed, and USERIN mass is user-supplied, so their ME is not filtered here (callers only
! skip exact zeros).

      USE SCONTR, ONLY                :  MELDOF

      IMPLICIT NONE
      TYPE(ELEMENT_CONTEXT), INTENT(INOUT) :: CTX

      INTEGER(LONG)                   :: DOF_TYPE(MELDOF)  ! DOF type of each row of ME

! **********************************************************************************************************************************
      IF ((CTX%TYPE(1:4) == 'ELAS') .OR. (CTX%TYPE == 'USERIN  ')) THEN
         RETURN
      ENDIF

      CALL GET_ELEM_MASS_DOF_TYPES ( CTX, DOF_TYPE )
      CALL FILTER_MASS_MATRIX ( CTX%ELDOF, DOF_TYPE, CTX%ME )

      RETURN

      END SUBROUTINE FILTER_ELEM_MASS_MATRIX

! ##################################################################################################################################

      RECURSIVE SUBROUTINE GET_ELEM_MASS_DOF_TYPES ( CTX, DOF_TYPE )
      USE ELEMENT_WORKSPACE, ONLY : ELEMENT_CONTEXT

! Sets the DOF type (translational, rotational or scalar) of each of the ELDOF DOF's of the current element, in the same order as
! the rows of ME. Uses the number of components of each of the element's grids, in the same way that ELDOF itself is calculated (see
! EMG/EMG1/ELEMENT_DATA_GATHERING.f03).

      USE DOF_ARRAY_INDEXING, ONLY    :  GET_GRID_NUM_COMPS

      IMPLICIT NONE
      TYPE(ELEMENT_CONTEXT), INTENT(INOUT) :: CTX

      CHARACTER(LEN=*), PARAMETER     :: SUBR_NAME = 'GET_ELEM_MASS_DOF_TYPES'

      INTEGER(LONG), INTENT(OUT)      :: DOF_TYPE(:)       ! DOF type of each element DOF
      INTEGER(LONG)                   :: I,J               ! DO loop indices
      INTEGER(LONG)                   :: K                 ! Element DOF number
      INTEGER(LONG)                   :: NUM_COMPS         ! 6 if a grid is a physical grid, 1 if a scalar point

! **********************************************************************************************************************************
      K = 0
      DO I=1,CTX%ELGP
         CALL GET_GRID_NUM_COMPS ( CTX%BGRID(I), NUM_COMPS, SUBR_NAME )
         DO J=1,NUM_COMPS
            K = K + 1
            IF      (NUM_COMPS == 1) THEN
               DOF_TYPE(K) = MASS_DOF_SCALAR
            ELSE IF (J <= 3) THEN
               DOF_TYPE(K) = MASS_DOF_TRAN
            ELSE
               DOF_TYPE(K) = MASS_DOF_ROT
            ENDIF
         ENDDO
      ENDDO

      RETURN

      END SUBROUTINE GET_ELEM_MASS_DOF_TYPES

! ##################################################################################################################################

      RECURSIVE SUBROUTINE FILTER_MASS_MATRIX ( N, DOF_TYPE, A )

! Removes roundoff-level terms from a small symmetric mass matrix A (an element mass matrix, or the 6 x 6 CONM2 mass matrix for a
! grid) by setting them to exactly zero. The tests are relative to the matrix's own diagonal terms, so the result does not depend on
! the unit system (or on WTMASS):

!   (1) A diagonal term A(i,i) is set to zero if |A(i,i)| < TOL*DMAX(t), where DMAX(t) is the largest |A(k,k)| over the DOF's k that
!       have the same type t as DOF i (translational, rotational or scalar). Each type has its own scale since the types have
!       different units (e.g. kg vs kg-m^2), whose ratio depends on the length unit and section size.

!   (2) An off-diagonal term A(i,j) is set to zero if either diagonal term A(i,i) or A(j,j) is zero (after test 1), or if
!       |A(i,j)| < TOL*SQRT(|A(i,i)|*|A(j,j)|). A valid (positive semi-definite) mass matrix has |A(i,j)| <= SQRT(A(i,i)*A(j,j)),
!       and a zero diagonal term requires the whole row and column to be zero, so any term remaining there is roundoff.

! TOL = MASS_FILTER_TOL (a multiple of the machine precision, independent of PARAM EPSIL)

      USE CONSTANTS_1, ONLY           :  ZERO

      IMPLICIT NONE

      INTEGER(LONG), INTENT(IN)       :: N                 ! Number of rows/cols of A to process
      INTEGER(LONG), INTENT(IN)       :: DOF_TYPE(:)       ! DOF type of each row of A (MASS_DOF_TRAN/ROT/SCALAR)
      INTEGER(LONG)                   :: I,J               ! DO loop indices

      REAL(DOUBLE), INTENT(INOUT)     :: A(:,:)            ! Mass matrix to filter (rows/cols 1 to N are processed)
      REAL(DOUBLE)                    :: DMAX(MASS_DOF_NTYPES)
!                                                            Largest |diagonal term| for each DOF type
      REAL(DOUBLE)                    :: SQRT_DIAG(N)      ! SQRT(|A(i,i)|) after test 1
      REAL(DOUBLE)                    :: TOL               ! Relative tolerance

      INTRINSIC                       :: DABS, DSQRT, MAX

! **********************************************************************************************************************************
      TOL = MASS_FILTER_TOL

! Test 1: diagonal terms, relative to the largest diagonal term of the same DOF type

      DMAX(:) = ZERO
      DO I=1,N
         DMAX(DOF_TYPE(I)) = MAX( DMAX(DOF_TYPE(I)), DABS(A(I,I)) )
      ENDDO

      DO I=1,N
         IF (DABS(A(I,I)) < TOL*DMAX(DOF_TYPE(I))) THEN
            A(I,I) = ZERO
         ENDIF
         SQRT_DIAG(I) = DSQRT(DABS(A(I,I)))                ! Product of square roots avoids over/underflow of A(i,i)*A(j,j)
      ENDDO

! Test 2: off-diagonal terms, relative to the (filtered) diagonal terms in their row and column

      DO I=1,N
         DO J=1,N
            IF (I == J) CYCLE
            IF ((SQRT_DIAG(I) == ZERO) .OR. (SQRT_DIAG(J) == ZERO)) THEN
               A(I,J) = ZERO
            ELSE IF (DABS(A(I,J)) < TOL*SQRT_DIAG(I)*SQRT_DIAG(J)) THEN
               A(I,J) = ZERO
            ENDIF
         ENDDO
      ENDDO

      RETURN

      END SUBROUTINE FILTER_MASS_MATRIX

   END MODULE MASS_MATRIX_FILTER
