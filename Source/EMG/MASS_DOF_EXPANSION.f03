! #################################################################################################################################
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

   MODULE MASS_DOF_EXPANSION

      USE ELEMENT_WORKSPACE, ONLY : DEFER_ELEMENT_DIAGNOSTIC
   IMPLICIT NONE

   PRIVATE

   PUBLIC :: EXPAND_MASS_DOFS

   CONTAINS
      RECURSIVE SUBROUTINE EXPAND_MASS_DOFS ( CTX, M_1DOF )
      USE ELEMENT_WORKSPACE, ONLY : ELEMENT_CONTEXT

! Copies per-node mass values to all 3 of each node's translational DOFs in the element mass matrix ME.

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE, LONG
      USE IOUNT1, ONLY                :  ERR, F06, WRT_ERR
      USE CONSTANTS_1, ONLY           :  ZERO
      USE SCONTR, ONLY                :  BLNK_SUB_NAM, FATAL_ERR, MEFE, SOL_NAME
      USE PARAMS, ONLY                :  COUPMASS

      IMPLICIT NONE
      TYPE(ELEMENT_CONTEXT), INTENT(INOUT) :: CTX

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)), PARAMETER :: SUBR_NAME = 'EXPAND_MASS_DOFS'

      INTEGER(LONG)                   :: I,J,L
      INTEGER(LONG)                   :: KI, KJ            ! For converting grid point number to element DOF number

      REAL(DOUBLE), INTENT(INOUT)     :: M_1DOF(CTX%ELGP,CTX%ELGP)
      REAL(DOUBLE)                    :: TOT, MID_SUM      ! Element mass; sum of the CQUAD8 midside row sums
      REAL(DOUBLE)                    :: RS(CTX%ELGP)          ! Row sums of the consistent mass
      LOGICAL                         :: SHELL, LUMPED

! **********************************************************************************************************************************

      ! Shells (CQUAD4, CTRIA3, CTRIA6, CQUAD8) follow MSC Nastran's PARAM COUPMASS:
      !   COUPMASS <= 0 (default -1), lumped mass in every solution:
      !      CQUAD4, CTRIA3, CTRIA6: the row sums of the consistent mass (CTRIA6: corners 0, midsides 1/3 each),
      !      CQUAD8: corners 0; the element mass goes to the midside grids in proportion to their row sums.
      !   COUPMASS > 0, coupled mass: the consistent mass in eigenvalue analysis; row sums (consistent GRAV/RFORCE loads) otherwise.
      ! Other elements (solids) keep the previous rule: SOL 101, 104, 105 must use a lumped mass matrix because GRAV and RFORCE
      ! assume a 6x6 block diagonal structure for MGG; SOL 103 uses the consistent mass because quadratic elements won't solve
      ! with this row sum mass lumping.
      SHELL  = ((CTX%TYPE(1:5) == 'QUAD4') .OR. (CTX%TYPE(1:5) == 'TRIA3') .OR. (CTX%TYPE == 'TRIA6   ') .OR. (CTX%TYPE == 'QUAD8   '))
      IF (SHELL) THEN
         LUMPED = (COUPMASS <= 0) .OR. (SOL_NAME(1:5) /= 'MODES')
      ELSE
         LUMPED = (SOL_NAME(1:5) /= 'MODES')
      ENDIF

      IF (LUMPED) THEN
         DO I=1,CTX%ELGP
            RS(I) = ZERO
            DO J=1,CTX%ELGP
               RS(I) = RS(I) + M_1DOF(I,J)
            ENDDO
         ENDDO
         TOT = SUM(RS)
         IF (SHELL .AND. (COUPMASS <= 0) .AND. (CTX%TYPE == 'QUAD8   ')) THEN
            MID_SUM = SUM(RS(5:8))                         ! CQUAD8 lumped as MSC: no mass at the corners
            RS(1:4) = ZERO
            IF (ABS(MID_SUM) > TINY(MID_SUM)) THEN
               RS(5:8) = RS(5:8)*(TOT/MID_SUM)
            ELSE IF (ABS(TOT) <= TINY(TOT)) THEN
               RS(5:8) = ZERO
            ELSE
               IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
               FATAL_ERR = FATAL_ERR + 1
               IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
               CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
               IF (WRT_ERR > 0) THEN
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  WRITE(ERR,1953) CTX%EID, MID_SUM, TOT
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  WRITE(F06,1953) CTX%EID, MID_SUM, TOT
               ELSE IF (CTX%NUM_EMG_FATAL_ERRS <= MEFE) THEN
                  CTX%ERR_SUB_NAM(CTX%NUM_EMG_FATAL_ERRS) = SUBR_NAME
                  CTX%EMG_IFE(CTX%NUM_EMG_FATAL_ERRS,1) = 1953
                  CTX%EMG_RFE(CTX%NUM_EMG_FATAL_ERRS,1) = MID_SUM
                  CTX%EMG_RFE(CTX%NUM_EMG_FATAL_ERRS,2) = TOT
               ENDIF
               RETURN
            ENDIF
         ENDIF
         M_1DOF(:,:) = ZERO
         DO I=1,CTX%ELGP
            M_1DOF(I,I) = RS(I)
         ENDDO
      ENDIF

      CTX%ME(:,:) = ZERO

                                                           ! Copy to all 3 translational DOFs of each node.
      DO I=1,CTX%ELGP
         DO J=1,CTX%ELGP
            KI = (I-1) * 6
            KJ = (J-1) * 6
            DO L=1,3
               CTX%ME(KI + L, KJ + L) = M_1DOF(I,J)
            ENDDO
         ENDDO
      ENDDO

      RETURN


! **********************************************************************************************************************************
 1953 FORMAT(' *ERROR  1953: CQUAD8 ELEMENT ',I8,' HAS ZERO MID-SIDE ROW-SUM MASS (',1ES9.2,')',                               &
             ' WITH NONZERO TOTAL MASS (',1ES9.2,')')

      END SUBROUTINE EXPAND_MASS_DOFS

   END MODULE MASS_DOF_EXPANSION
