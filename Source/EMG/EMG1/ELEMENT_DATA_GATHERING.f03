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

   MODULE ELEMENT_DATA_GATHERING

      USE ELEMENT_WORKSPACE, ONLY : DEFER_ELEMENT_DIAGNOSTIC
   USE ELEMENT_LOOKUPS, ONLY :  GET_ELEM_AGRID_BGRID, GET_ELGP

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: ELMDAT1, ELMDAT2

   CONTAINS

      RECURSIVE SUBROUTINE ELMDAT1 ( CTX, INT_ELEM_ID, WRITE_WARN )
      USE ELEMENT_WORKSPACE, ONLY : ELEMENT_CONTEXT

! Generates small arrays of elem data, for use by subroutine EMG, one elem at a time for all elems. Arrays generated are:

!   XEB      : basic coords of grids for 1 elem
!   V VECTOR : for some 1-D elems
!   EPROP    : array of elem geometric properties
!   ISOLID   : data for 3-D elems defining options from the PSOLID Bulk Data entry
!   EMAT     : material property data
!   PIN FLAG : Pin flag data for some elems
!   OFFSETS  : offsets for some elems

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE
      USE IOUNT1, ONLY                :  WRT_ERR, ERR, F06
      USE SCONTR, ONLY                :  FATAL_ERR, MEDAT0_CUSERIN, MELGP, MEMATC, MEMATR, MEPROP, METYPE, MOFFSET, MRMATLC,       &
                                         MRPBAR, MRPBEAM, MRPBUSH, MRPELAS, MRPROD, MRPSHEAR, MRPUSER1, MPSOLID, BLNK_SUB_NAM,     &
                                         NCORD, NGRID, SOL_NAME
      USE SCONTR, ONLY                :  DEDAT_Q4_MATANG_KEY, DEDAT_Q4_THICK_KEY, DEDAT_Q4_POFFS_KEY,                              &
                                         DEDAT_T3_MATANG_KEY, DEDAT_T3_THICK_KEY, DEDAT_T3_POFFS_KEY,                              &
                                                              DEDAT_Q8_THICK_KEY, DEDAT_Q8_POFFS_KEY,                      &
                                         DEDAT_T6_THICK_KEY, DEDAT_T6_POFFS_KEY
      USE PARAMS, ONLY                :  EPSIL, TSTM_DEF
      USE TIMDAT, ONLY                :  TSEC
      USE CONSTANTS_1, ONLY           :  ZERO, ONEPM4, ONE, TWO
      USE DEBUG_PARAMETERS, ONLY      :  DEBUG
      USE MODEL_STUF, ONLY            :  BAROFF, BUSHOFF, CORD, EDAT, ELMTYP, EOFF, EPNT, ETYPE, GRID, RGRID, GRID_ID, &
                                         MATANGLE, MATL, NUM_SEi, PBAR, PBEAM, PCOMP, PLATEOFF, PLATETHICK, PROD, PSHEAR, &
                                         PSHEL, PSOLID, PUSER1, PUSERIN, RMATL, RPBAR, RPBEAM, RPBUSH, RPELAS, RPROD, &
                                         RPSHEAR, RPSHEL, RPUSER1, VVEC

      USE MODEL_STUF, ONLY            :  USERIN_MAT_NAMES

      USE DATE_TIME_UTILS, ONLY       :  OURTIM
      USE FILE_LIFECYCLE, ONLY   :  OUTA_HERE
      USE DOF_ARRAY_INDEXING, ONLY    :  GET_ARRAY_ROW_NUM, GET_GRID_NUM_COMPS
      USE VECTOR_GEOMETRY, ONLY       :  GEN_T0L
      USE MODEL_STORAGE_DEALLOCATION, ONLY:  DEALLOCATE_MODEL_STUF
      USE MODEL_STORAGE_ALLOCATION, ONLY:  ALLOCATE_MODEL_STUF

      IMPLICIT NONE
      TYPE(ELEMENT_CONTEXT), INTENT(INOUT) :: CTX

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)), PARAMETER :: SUBR_NAME = 'ELMDAT1'
      CHARACTER(LEN=*), INTENT(IN)    :: WRITE_WARN         ! If 'Y' write warning messages, otherwise do not
      CHARACTER( 1*BYTE)              :: GET_VVEC           ! If 'Y' run code to get VVEC
      CHARACTER( 1*BYTE)              :: VVEC_DEFINED       ! If 'Y' then a VVEC was found for elements that require one
      LOGICAL                         :: HEXA8_BUBBLE       ! HEXA8 with IN = BUBBLE (not blank): always the enhanced element

      INTEGER(LONG), INTENT(IN)       :: INT_ELEM_ID        ! Internal element ID
      INTEGER(LONG)                   :: ACID               ! Actual coord sys ID

      INTEGER(LONG)                   :: EPNTK              ! Value from array EPNT at the row for this internal elem ID. It is the
!                                                             row number in array EDAT where data begins for this element.

      INTEGER(LONG)                   :: IPNTR              ! Pointer into an array
      INTEGER(LONG)                   :: VVEC_FLAG          ! Either actual grid ID for V vector or -IVVEC

      INTEGER(LONG)                   :: I,J                ! DO loop indices
      INTEGER(LONG)                   :: IERROR             ! Local error count
      INTEGER(LONG)                   :: ICID               ! Internal coord sys ID
      INTEGER(LONG)                   :: IGID_V             ! Internal grid ID for V vector
      INTEGER(LONG)                   :: USERIN_INDEX_COMP  ! Index in EDAT where displ comp list begins
      INTEGER(LONG)                   :: USERIN_INDEX_GRID  ! Index in EDAT where grid list begins
      INTEGER(LONG)                   :: IPIN(2)            ! Pinflag fields from EDAT for a BAR or BEAM elem
      INTEGER(LONG)                   :: IREM               ! Indicator that a pinflag has digits different than 1,2,3,4,5 or 6
      INTEGER(LONG)                   :: IROW               ! Row no. in a real array where data is found for this element
      INTEGER(LONG)                   :: IVVEC              ! Row number in VVEC where V vector for this elem is found
      INTEGER(LONG)                   :: DELTA              ! Delta EDAT row count to get to plate thickness key for QUAD, TRIA
      INTEGER(LONG)                   :: NFLAG              ! Row number in array DOFPIN
      INTEGER(LONG)                   :: NUM_COMPS          ! No. displ components (1 for SPOINT, 6 for actual grid)
      INTEGER(LONG)                   :: NUMMAT             ! No. matl properties for an element type


      REAL(DOUBLE)                    :: DXI                ! An offset distance in direction 1
      REAL(DOUBLE)                    :: DYI                ! An offset distance in direction 2
      REAL(DOUBLE)                    :: DZI                ! An offset distance in direction 3
      REAL(DOUBLE)                    :: EPS1               ! A small number to compare for real zero
      REAL(DOUBLE)                    :: K_BUSH(6),B_BUSH(6)! Values read from PBUSH for stiffness, damping
      REAL(DOUBLE)                    :: PHID, THETAD       ! Outputs from subr GEN_T0L
      REAL(DOUBLE)                    :: THICK_AVG          ! Average of all THICK(i)
      REAL(DOUBLE)                    :: T0G(3,3)           ! Matrix to transform V vector from global to basic coords
      REAL(DOUBLE)                    :: VV(3)              ! V vector in basic coords for this elem

      INTRINSIC                       :: MOD, FLOOR



! **********************************************************************************************************************************
      EPS1 = EPSIL(1)

      EPNTK     = EPNT(INT_ELEM_ID)
      CTX%TYPE      = ETYPE(INT_ELEM_ID)
      CTX%EID       = EDAT(EPNTK)
      CTX%INTL_PID  = EDAT(EPNTK+1)

! ELGP is the number of G.P.'s for this elem. Call GET_ELGP to find out how many grids there are for elem type TYPE

      CALL GET_ELGP ( CTX, INT_ELEM_ID )
      IF (CTX%REQUIRES_SERIAL) RETURN


! Make sure that NUM_SEi < ELGP+1 (for all but USERIN). This required in LINK9 where stresses are output with element corner values

      IF (CTX%TYPE(1:6) /= 'USERIN') THEN
         DO J=1,METYPE
            IF (ELMTYP(J) == CTX%TYPE) THEN
               IF (NUM_SEi(J) > (CTX%ELGP + 1)) THEN
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  WRITE(ERR,1957) SUBR_NAME, CTX%TYPE, NUM_SEi(J), CTX%ELGP
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  WRITE(F06,1957) SUBR_NAME, CTX%TYPE, NUM_SEi(J), CTX%ELGP
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  FATAL_ERR = FATAL_ERR + 1
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  CALL OUTA_HERE ( 'Y' )
               ENDIF
            ENDIF
         ENDDO
      ENDIF

! Set CAN_ELEM_TYPE_OFFSET and test to make sure we have dimensioned OFFDIS, OFFSET properly

      ! *** NOTE: CHECK CODE FOR 3D ELEMS IF THEY ARE TO HAVE OFFSET. GRID ORDER MAY GET CHANGED IN SUBR EDAT_FIXUP (SEE EMG)
      IF ((CTX%TYPE == 'BAR     ') .OR. (CTX%TYPE == 'BEAM    ') .OR. (CTX%TYPE == 'BUSH    ') .OR. (CTX%TYPE(1:5) == 'TRIA3'   ) .OR.             &
          (CTX%TYPE(1:5) == 'QUAD4'   ) .OR. (CTX%TYPE(1:5) == 'QUAD8'   ) .OR. (CTX%TYPE == 'TRIA6   ')) THEN
         CTX%CAN_ELEM_TYPE_OFFSET = 'Y'
      ELSE
         CTX%CAN_ELEM_TYPE_OFFSET = 'N'
      ENDIF

      IF ((CTX%CAN_ELEM_TYPE_OFFSET == 'Y') .AND. (CTX%ELGP > MOFFSET)) THEN
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(ERR,1954) SUBR_NAME, MOFFSET, CTX%ELGP, CTX%TYPE
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,1954) SUBR_NAME, MOFFSET, CTX%ELGP, CTX%TYPE
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         FATAL_ERR = FATAL_ERR + 1
      ENDIF

! **********************************************************************************************************************************
! AGRID/BGRID contain the G.P. no's (actual/internal) for points that the elem connects to (not for the v vector)

      CALL GET_ELEM_AGRID_BGRID ( CTX, INT_ELEM_ID, 'Y' )
      IF (CTX%REQUIRES_SERIAL) RETURN

! ELDOF are the number of DOF's for this elem

      CTX%ELDOF = 0
      DO I=1,CTX%ELGP
         CALL GET_GRID_NUM_COMPS ( CTX%BGRID(I), NUM_COMPS, SUBR_NAME )
         CTX%ELDOF = CTX%ELDOF + NUM_COMPS
      ENDDO

! Obtain the coordinates of the G.P.'s for this element

      CTX%XEB = ZERO

      DO I=1,CTX%ELGP
         CTX%XEB(I,1) = RGRID(CTX%BGRID(I),1)
         CTX%XEB(I,2) = RGRID(CTX%BGRID(I),2)
         CTX%XEB(I,3) = RGRID(CTX%BGRID(I),3)
      ENDDO

! For BUSH, make sure CID (field 9 of CBUSH) was specified if the 2 grids are coincident

      IF (CTX%TYPE == 'BUSH    ') THEN
         CTX%BUSH_CID = EDAT(EPNTK+6)
         IF (CTX%ELGP > 1) THEN
            DXI = CTX%XEB(2,1) - CTX%XEB(1,1)
            DYI = CTX%XEB(2,2) - CTX%XEB(1,2)
            DZI = CTX%XEB(2,3) - CTX%XEB(1,3)
!xx         IF (DXI*DXI + DYI*DYI + DZI*DZI < ONEPM6) THEN
            IF ((DABS(DXI) < ONEPM4) .AND. (DABS(DYI) < ONEPM4) .AND. (DABS(DZI) < ONEPM4)) THEN
               IF (CTX%BUSH_CID < 0) THEN
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  FATAL_ERR = FATAL_ERR + 1
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS +1
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  WRITE(ERR,1960) CTX%TYPE, CTX%EID, CTX%BUSH_CID
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  WRITE(F06,1960) CTX%TYPE, CTX%EID, CTX%BUSH_CID
               ENDIF
            ENDIF
         ENDIF
      ENDIF

! Obtain the V vector if this is BAR, BEAM, BUSH or USER1 elem. The V vector specification is in EDAT just after the elem G.P.'s.
! If this is a positive number, then it is the G.P. no. from the connection card giving a point on the V vector.
! If it is a neg number it is in VVEC at the row equal to the positive value of the neg number in EDAT. However we
! will have to transform V to basic coords if AGRID(I) global system is not basic. The V vector in basic coord dirs
! is put into XEB after the grid point locations of the elem grid points. Thus, the last row in XEB is a vector,
! measured from grid a, in the basic coord directions along the v vector.
! NOTE: For BUSH elements with a CID (field 9 on CBUSH) > 0, the element coord system is defined by CID and no V vector is required

      GET_VVEC         = 'Y'
      VVEC_DEFINED     = 'N'
      CTX%BUSH_VVEC_OR_CID = 'Y'
      VV = ZERO
      IF ((CTX%TYPE == 'BAR     ') .OR. (CTX%TYPE == 'BEAM    ') .OR. (CTX%TYPE == 'BUSH    ') .OR. (CTX%TYPE == 'USER1   ')) THEN

         VVEC_FLAG = 0
         IF     ((CTX%TYPE == 'BAR     ') .OR. (CTX%TYPE == 'BEAM    ')) THEN
            VVEC_FLAG = EDAT(EPNTK+4)
         ELSE IF (CTX%TYPE == 'USER1   ') THEN
            VVEC_FLAG = EDAT(EPNTK+6)
         ELSE IF (CTX%TYPE == 'BUSH    ') THEN
            VVEC_FLAG = EDAT(EPNTK+5)
            CTX%BUSH_VVEC = VVEC_FLAG                          ! BUSH_VVEC is in module MODEL_STUF and is used in subr ELMGM1_BUSH
!xx         ACID = BUSH_CID
            IF (CTX%BUSH_CID >= 0) THEN                        ! CID >= 0 for BUSH means VVEC is defined by coord sys in BUSH_CID
               GET_VVEC = 'N'
            ENDIF
         ENDIF
         IF (GET_VVEC == 'Y') THEN

            IF (VVEC_FLAG > 0) THEN                        ! V vector is defined by a grid point

               CALL GET_ARRAY_ROW_NUM ( 'GRID_ID', SUBR_NAME, NGRID, GRID_ID, VVEC_FLAG, IGID_V )
               IF (IGID_V == -1) THEN
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  WRITE(ERR,1900) CTX%AGRID(I),CTX%EID,CTX%TYPE
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  WRITE(F06,1900) CTX%AGRID(I),CTX%EID,CTX%TYPE
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  FATAL_ERR = FATAL_ERR + 1
               ELSE
                  VVEC_DEFINED = 'Y'
                  CTX%XEB(CTX%ELGP+1,1) = RGRID(IGID_V,1)
                  CTX%XEB(CTX%ELGP+1,2) = RGRID(IGID_V,2)
                  CTX%XEB(CTX%ELGP+1,3) = RGRID(IGID_V,3)
               ENDIF

            ELSE IF (VVEC_FLAG < 0) THEN                   ! V vector is an actual vector

               IF (CTX%BGRID(1) /= -1) THEN                    ! If grid not defined an error was set in subr GET_ELEM_AGRID_BGRID

                  ACID = GRID(CTX%BGRID(1),3)                  ! Global coord sys ID
                  IVVEC = -VVEC_FLAG
                  IF (ACID /= 0) THEN                      ! Need to transform V vector to basic coords
                     DO I=1,NCORD
                        IF (ACID == CORD(I,2)) THEN        ! ACID global coord system exists. It was checked in CORDP_PROC
                           ICID = I
                           EXIT
                        ENDIF
                     ENDDO

                     CALL GEN_T0L ( CTX%BGRID(1), ICID, THETAD, PHID, T0G )
                     DO J=1,3
                        VV(J) = T0G(J,1)*VVEC(IVVEC,1) + T0G(J,2)*VVEC(IVVEC,2) + T0G(J,3)*VVEC(IVVEC,3)
                     ENDDO
                     DO J=1,3
                        CTX%XEB(CTX%ELGP+1,J) = CTX%XEB(1,J) + VV(J)   ! Basic coords at end of V vector
                     ENDDO

                  ELSE                                     ! V vector was in basic coords

                     DO J=1,3
                        CTX%XEB(CTX%ELGP+1,J) = CTX%XEB(1,J) + VVEC(IVVEC,J)
                     ENDDO

                  ENDIF

               ENDIF

               VVEC_DEFINED = 'Y'

            ELSE IF (VVEC_FLAG == 0)  THEN

               IF (CTX%TYPE == 'BUSH    ') THEN                ! vvec and CID not spec for BUSH so need to test EPROP later
                  CTX%BUSH_VVEC_OR_CID = 'N'                   ! (NOTE: already made sure CID was defined if GA, GB coincident)
               ENDIF

            ENDIF

         ENDIF

      ENDIF

      IF ((CTX%TYPE == 'BUSH    ') .AND. (DEBUG(110) > 0)) THEN
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         write(f06,*) ' ==================================================================='
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         write(f06,*) ' DEBUG(110) for subr DEBUG_ELMDAT1_FOR_BUSH needs rewrite 2021-08-28'
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         write(f06,*) ' ==================================================================='
         CALL DEBUG_ELMDAT1_FOR_BUSH
         IF (CTX%REQUIRES_SERIAL) RETURN
      ENDIF

! If BAR, BEAM elem, make sure a V vector was specified.

      IF ((CTX%TYPE == 'BAR     ') .OR. (CTX%TYPE == 'BEAM    ') .AND. (GET_VVEC == 'Y')) THEN
         IF (VVEC_DEFINED /= 'Y') THEN
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1902) CTX%TYPE, CTX%EID
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1902) CTX%TYPE, CTX%EID
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
         ENDIF
      ENDIF

! **********************************************************************************************************************************
! For BUSH, get coord systems

      IF (CTX%TYPE == 'BUSH    ') THEN
         CTX%BUSH_CID  = EDAT(EPNTK+6)
         CTX%BUSH_OCID = EDAT(EPNTK+7)
      ENDIF

! **********************************************************************************************************************************
! Generate EPROP elem properties for this element. Shell elems with PCOMP props are handled in subr SHELL_ABD_MATRICES.
! Note solid elements have no real property data

      CTX%EPROP = ZERO

      IF      (CTX%TYPE == 'BAR     ') THEN
         DO I=1,MRPBAR
            CTX%EPROP(I) = RPBAR(CTX%INTL_PID,I)
         ENDDO

      ELSE IF (CTX%TYPE == 'BEAM    ') THEN
         DO I=1,MRPBEAM
            CTX%EPROP(I) = RPBEAM(CTX%INTL_PID,I)
         ENDDO

      ELSE IF (CTX%TYPE == 'BUSH    ') THEN
         DO I=1,MRPBUSH
            CTX%EPROP(I) = RPBUSH(CTX%INTL_PID,I)
            IF (CTX%BUSH_VVEC_OR_CID == 'N') THEN              ! Check K2,3,5,6 and B2,3,5,6 = zero when no vvec or CID on BUSH
               DO J=1,6                                    ! (NOTE: already made sure CID was defined if GA, GB coincident)
                  K_BUSH(J) = CTX%EPROP(J)
                  B_BUSH(J) = CTX%EPROP(J+6)
               ENDDO
               IF ((ABS(K_BUSH(2)) > 0) .OR. (ABS(K_BUSH(3)) > 0) .OR. (ABS(K_BUSH(5)) > 0) .OR. (ABS(K_BUSH(6)) > 0) .OR.         &
                   (ABS(B_BUSH(2)) > 0) .OR. (ABS(B_BUSH(3)) > 0) .OR. (ABS(B_BUSH(5)) > 0) .OR. (ABS(B_BUSH(6)) > 0)) THEN
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  WRITE(ERR,1902) CTX%TYPE, CTX%EID
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  WRITE(F06,1902) CTX%TYPE, CTX%EID
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  FATAL_ERR = FATAL_ERR + 1
               ENDIF
            ENDIF
         ENDDO

      ELSE IF (CTX%TYPE(1:4) == 'ELAS') THEN
         DO I=1,MRPELAS
            CTX%EPROP(I) = RPELAS(CTX%INTL_PID,I)
         ENDDO

      ELSE IF (CTX%TYPE == 'ROD     ') THEN
         DO I=1,MRPROD
            CTX%EPROP(I) = RPROD(CTX%INTL_PID,I)
         ENDDO

      ELSE IF (CTX%TYPE == 'SHEAR   ') THEN
         DO I=1,MRPSHEAR
            CTX%EPROP(I) = RPSHEAR(CTX%INTL_PID,I)
         ENDDO

      ELSE IF ((CTX%TYPE(1:5) == 'TRIA3') .OR. (CTX%TYPE(1:5) == 'QUAD4') .OR. (CTX%TYPE(1:5) == 'QUAD8') .OR. (CTX%TYPE == 'TRIA6   ')) THEN

                                                           ! For elems that not composites do EPROP in subr SHELL_ABD_MATRICES)
         IF (CTX%PCOMP_PROPS == 'N') THEN                      ! Shell properties are in array PSHELL (except maybe membrane thickness)

            CTX%EPROP( 2) = RPSHEL(CTX%INTL_PID, 2)                ! 12*IB/(TM^3)

            IF (PSHEL(CTX%INTL_PID,6) == 0) THEN               ! Use TS/TM from PSHEL card for EPROP( 3)
               CTX%EPROP( 3) = RPSHEL(CTX%INTL_PID, 3)
            ELSE                                           ! Use default TS/TM (=5/6 unless PARAM TSTM card reset this)
               CTX%EPROP( 3) = TSTM_DEF
            ENDIF

            CTX%EPROP( 4) = RPSHEL(CTX%INTL_PID, 4)                ! NSM
            CTX%EPROP( 5) = RPSHEL(CTX%INTL_PID, 5)                ! ZS(1)
            CTX%EPROP( 6) = RPSHEL(CTX%INTL_PID, 6)                ! ZS(2)

            THICK_AVG = ZERO                               ! DELTA locates where thickness key is in EDAT (rel to EID) for plates
            IF (CTX%TYPE(1:5) == 'QUAD4') THEN
               DELTA = DEDAT_Q4_THICK_KEY
            ELSE IF (CTX%TYPE(1:5) == 'TRIA3') THEN
               DELTA = DEDAT_T3_THICK_KEY
            ELSE IF (CTX%TYPE(1:5) == 'QUAD8') THEN
               DELTA = DEDAT_Q8_THICK_KEY
            ELSE
               DELTA = DEDAT_T6_THICK_KEY
            ENDIF

            IF (EDAT(EPNTK+DELTA) > 0) THEN                ! Membrane thickness was defined as grid thicknesses on connection entry
               IPNTR = EDAT(EPNTK+DELTA)
               DO I=1,CTX%ELGP
                  CTX%EPROP(6+I) = PLATETHICK(IPNTR+I-1)
                  THICK_AVG  = THICK_AVG + PLATETHICK(IPNTR+I-1)/CTX%ELGP
               ENDDO
               IF (DABS(CTX%EPROP(5)) == ZERO) THEN            ! Since thick was defined on conn entry, reset Z1,2 if they were zero
                  CTX%EPROP(5) = -THICK_AVG/TWO
               ENDIF
               IF (DABS(CTX%EPROP(6)) == ZERO) THEN
                  CTX%EPROP(6) =  THICK_AVG/TWO
               ENDIF
            ELSE                                           ! Membrane thickness was defined on PSHELL
               THICK_AVG = RPSHEL(CTX%INTL_PID,1)
            ENDIF

            CTX%EPROP(1) = THICK_AVG
            IF (DABS(THICK_AVG) < DABS(EPS1)) THEN         ! Membrane thickness cannot be zero
               IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
               WRITE(ERR,1949) CTX%TYPE, CTX%EID, THICK_AVG
               IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
               WRITE(F06,1949) CTX%TYPE, CTX%EID, THICK_AVG
               IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
               CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
               IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
               FATAL_ERR          = FATAL_ERR + 1
            ENDIF

         ELSE                                              ! EPROP will be set in subr SHELL_ABD_MATRICES for PCOMP's

         ENDIF


      ELSE IF (CTX%TYPE == 'USER1   ') THEN
         DO I=1,MRPUSER1
            CTX%EPROP(I) = RPUSER1(CTX%INTL_PID,I)
         ENDDO

      ENDIF

! **********************************************************************************************************************************
! Generate ISOLID array of solid element integer data (matl coord system, integration order, stress location, scheme)

      IF ((CTX%TYPE(1:4) == 'HEXA') .OR. (CTX%TYPE(1:5) == 'PENTA') .OR. (CTX%TYPE(1:5) == 'TETRA')) THEN
         DO I=1,MPSOLID
            CTX%ISOLID(I) = PSOLID(CTX%INTL_PID,I)
         ENDDO
      ENDIF

! Set default integration order if IN = blank. For HEXA8, ISOLID(4) = 0 (IN = BUBBLE) selects the enhanced assumed strain element
! with 2x2x2 integration (see subr HEXA), which is the counterpart of the Nastran bubble-function CHEXA8. IN = blank selects it
! too, unless ISOP = FULL (resolved after ISOP below). As in Nastran, IN = TWO or THREE selects the reduced shear (ISOP blank or
! REDUCED) or the standard isoparametric (ISOP = FULL) element with that integration order. IN = BUBBLE is an explicit request for
! the enhanced element, so it selects it whatever ISOP says (Nastran defines BUBBLE only with ISOP blank or REDUCED).

      HEXA8_BUBBLE = (CTX%TYPE == 'HEXA8') .AND. (CTX%ISOLID(4) == 0)

      IF ((CTX%TYPE == 'HEXA20') .OR. (CTX%TYPE(1:5) == 'PENTA') .OR. (CTX%TYPE(1:5) == 'TETRA')) THEN
         IF (CTX%ISOLID(4) == 0) THEN                          ! IN = BUBBLE is only meaningful for HEXA8
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1965) "IN","BUBBLE",CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1965) "IN","BUBBLE",CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
         ENDIF
      ENDIF

      IF (CTX%ISOLID(4) == -1) THEN

        IF (CTX%TYPE == 'HEXA8'  ) THEN
            CTX%ISOLID(4) = 0
        ELSE IF (CTX%TYPE == 'HEXA20' ) THEN
            CTX%ISOLID(4) = 3
        ELSE IF (CTX%TYPE == 'PENTA6' ) THEN
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1964) CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1964) CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
        ELSE IF (CTX%TYPE == 'PENTA15') THEN
            CTX%ISOLID(4) = 3
        ELSE IF (CTX%TYPE == 'TETRA4' ) THEN
            CTX%ISOLID(4) = 2
        ELSE IF (CTX%TYPE == 'TETRA10') THEN
            CTX%ISOLID(4) = 3
        ELSE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1967) SUBR_NAME
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1967) SUBR_NAME
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
        ENDIF

      ELSE IF (CTX%ISOLID(4) == 2) THEN

        IF (CTX%TYPE == 'TETRA10') THEN
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1965) "IN","TWO",CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1965) "IN","TWO",CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
        END IF

      END IF

! Set reduced/standard integration option if ISOP = blank, 0, or 1

      IF (CTX%ISOLID(6) == -3) then ! -3 means ISOP = 1

        IF ((CTX%TYPE == 'HEXA8'  ) .OR. (CTX%TYPE == 'HEXA20' ) .OR. (CTX%TYPE == 'PENTA6' ) .OR. (CTX%TYPE == 'PENTA15')) THEN
          CTX%ISOLID(6) = 1
        ELSE IF ((CTX%TYPE == 'TETRA4' ) .OR. (CTX%TYPE == 'TETRA10')) THEN
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1965) "ISOP","1",CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1965) "ISOP","1",CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
        ELSE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1967) SUBR_NAME
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1967) SUBR_NAME
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
        ENDIF

      ELSE IF (CTX%ISOLID(6) == -2) then ! -2 means ISOP = 0

        IF ((CTX%TYPE == 'HEXA8'  ) .OR. (CTX%TYPE == 'HEXA20' ) .OR. (CTX%TYPE == 'PENTA6' ) .OR. (CTX%TYPE == 'PENTA15')) THEN
          CTX%ISOLID(6) = 0
        ELSE IF ((CTX%TYPE == 'TETRA4' ) .OR. (CTX%TYPE == 'TETRA10')) THEN
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1965) "ISOP","0",CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1965) "ISOP","0",CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
        ELSE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1967) SUBR_NAME
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1967) SUBR_NAME
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
        ENDIF

      ELSE IF (CTX%ISOLID(6) == -1) then ! -1 means ISOP = blank

        IF ((CTX%TYPE == 'HEXA8'  ) .OR. (CTX%TYPE == 'HEXA20' ) .OR. (CTX%TYPE == 'PENTA6' ) .OR. (CTX%TYPE == 'PENTA15')) THEN
          CTX%ISOLID(6) = 0
        ELSE IF ((CTX%TYPE == 'TETRA4' ) .OR. (CTX%TYPE == 'TETRA10')) THEN
          CTX%ISOLID(6) = 1
        ELSE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1967) SUBR_NAME
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1967) SUBR_NAME
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
        ENDIF

      ELSE IF (CTX%ISOLID(6) == 0) then ! 0 means ISOP = REDUCED

        IF ((CTX%TYPE == 'TETRA4' ) .OR. (CTX%TYPE == 'TETRA10')) THEN
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1965) "ISOP","REDUCED",CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1965) "ISOP","REDUCED",CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
        ENDIF

      END IF

      IF ((CTX%TYPE == 'HEXA8') .AND. (CTX%ISOLID(4) == 0) .AND. (.NOT. HEXA8_BUBBLE) .AND. (CTX%ISOLID(6) == 1)) THEN
         CTX%ISOLID(4) = 2                                     ! IN = blank, ISOP = FULL: standard isoparametric element, 2x2x2
      ENDIF


! **********************************************************************************************************************************
! Generate EMAT matl props for this elem.  Shell elems with PCOMP_PROPS are handled in subr SHELL_ABD_MATRICES.
! The internal matl ID is in the PROD, PBAR, PBEAM, PSHEL, etc, data sets. There are no matl props for BUSH

      DO I=1,MEMATR
         DO J=1,MEMATC
            CTX%EMAT(I,J) = ZERO
         ENDDO
      ENDDO

      DO I=1,MEMATC
         CTX%MTRL_TYPE(I) = 0
      ENDDO

      IF      (CTX%TYPE == 'BAR     ') THEN

         CTX%INTL_MID(1)  = PBAR(CTX%INTL_PID,2)
         CTX%MTRL_TYPE(1) = MATL(CTX%INTL_MID(1),2)
         IF (CTX%MTRL_TYPE(1) /= 1) THEN                       ! Must be MAT1 for BAR
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1915) CTX%TYPE, CTX%EID
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1915) CTX%TYPE, CTX%EID
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
         ENDIF
         NUMMAT = 1

      ELSE IF (CTX%TYPE == 'BEAM    ') THEN

         CTX%INTL_MID(1)  = PBEAM(CTX%INTL_PID,2)
         CTX%MTRL_TYPE(1) = MATL(CTX%INTL_MID(1),2)
         IF (CTX%MTRL_TYPE(1) /= 1) THEN                       ! Must be MAT1 for BEAM
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1915) CTX%TYPE, CTX%EID
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1915) CTX%TYPE, CTX%EID
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
         ENDIF
         NUMMAT = 1

      ELSE IF ((CTX%TYPE(1:4) == 'HEXA') .OR. (CTX%TYPE(1:5) == 'PENTA') .OR. (CTX%TYPE(1:5) == 'TETRA')) THEN

         CTX%INTL_MID(1) = PSOLID(CTX%INTL_PID,2)
         CTX%MTRL_TYPE(1) = MATL(CTX%INTL_MID(1),2)                ! Must be MAT1 or MAT9 for solids
         IF ((CTX%MTRL_TYPE(1) /= 1) .AND. (CTX%MTRL_TYPE(1) /= 9)) THEN
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1958) CTX%TYPE, CTX%EID
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1958) CTX%TYPE, CTX%EID
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
         ENDIF
         NUMMAT = 1

      ELSE IF (CTX%TYPE == 'ROD     ') THEN

         CTX%INTL_MID(1) = PROD(CTX%INTL_PID,2)
         CTX%MTRL_TYPE(1) = MATL(CTX%INTL_MID(1),2)
         IF (CTX%MTRL_TYPE(1) /= 1) THEN                       ! Must be MAT1 for ROD
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1915) CTX%TYPE, CTX%EID
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1915) CTX%TYPE, CTX%EID
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
         ENDIF
         NUMMAT = 1

      ELSE IF (CTX%TYPE == 'SHEAR   ') THEN

         CTX%INTL_MID(1)  = PSHEAR(CTX%INTL_PID,2)
         CTX%MTRL_TYPE(1) = MATL(CTX%INTL_MID(1),2)
         IF (CTX%MTRL_TYPE(1) /= 1) THEN                       ! Must be MAT1 for SHEAR
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1915) CTX%TYPE, CTX%EID
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1915) CTX%TYPE, CTX%EID
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1
         ENDIF
         NUMMAT = 1

      ELSE IF ((CTX%TYPE(1:5) == 'TRIA3') .OR. (CTX%TYPE(1:5) == 'QUAD4') .OR. (CTX%TYPE(1:5) == 'QUAD8') .OR. (CTX%TYPE == 'TRIA6   ')) THEN
                                                           ! For elems that are not composites do EMAT in subr SHELL_ABD_MATRICES)
         IF (CTX%PCOMP_PROPS == 'N') THEN
            CTX%INTL_MID(1) = PSHEL(CTX%INTL_PID,2)
            IF (CTX%INTL_MID(1) /= 0) THEN
               CTX%MTRL_TYPE(1) = MATL(CTX%INTL_MID(1),2)
            ENDIF

            CTX%INTL_MID(2) = PSHEL(CTX%INTL_PID,3)
            IF (CTX%INTL_MID(2) /= 0) THEN
               CTX%MTRL_TYPE(2) = MATL(CTX%INTL_MID(2),2)
            ENDIF

            CTX%INTL_MID(3) = PSHEL(CTX%INTL_PID,4)
            IF (CTX%INTL_MID(3) /= 0) THEN
               CTX%MTRL_TYPE(3) = MATL(CTX%INTL_MID(3),2)
            ENDIF

            CTX%INTL_MID(4) = PSHEL(CTX%INTL_PID,5)
            IF (CTX%INTL_MID(4) /= 0) THEN
               CTX%MTRL_TYPE(4) = MATL(CTX%INTL_MID(4),2)
            ENDIF

            NUMMAT = 4

            DO I=1,NUMMAT                                  ! Must be MAT1, MAT2 or MAT8 for plate elems
               IF (CTX%MTRL_TYPE(I) /= 0) THEN                 ! as long as a material was defined
                  IF ((CTX%MTRL_TYPE(I) /= 1) .AND. (CTX%MTRL_TYPE(I) /= 2) .AND. (CTX%MTRL_TYPE(I) /= 8)) THEN
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     WRITE(ERR,1920) CTX%TYPE, CTX%EID
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     WRITE(F06,1920) CTX%TYPE, CTX%EID
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     FATAL_ERR = FATAL_ERR + 1
                  ENDIF
               ENDIF
            ENDDO

         ENDIF

      ELSE IF (CTX%TYPE == 'USER1   ') THEN

         CTX%INTL_MID(1)  = PUSER1(CTX%INTL_PID,2)
         CTX%MTRL_TYPE(1) = MATL(CTX%INTL_MID(1),2)

         CTX%INTL_MID(2)  = PUSER1(CTX%INTL_PID,3)
         CTX%MTRL_TYPE(2) = MATL(CTX%INTL_MID(2),2)

         CTX%INTL_MID(3)  = PUSER1(CTX%INTL_PID,4)
         CTX%MTRL_TYPE(3) = MATL(CTX%INTL_MID(3),2)

         NUMMAT = 3

         DO I=1,NUMMAT                                     ! Must be MAT1 or MAT8 for USER1 elements
            IF ((CTX%MTRL_TYPE(I) /= 1) .AND. (CTX%MTRL_TYPE(I) /= 8)) THEN
               IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
               WRITE(ERR,1920) CTX%TYPE, CTX%EID
               IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
               WRITE(F06,1920) CTX%TYPE, CTX%EID
               IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
               CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
               IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
               FATAL_ERR = FATAL_ERR + 1
            ENDIF
         ENDDO

      ENDIF

      IF ((CTX%TYPE /= 'BUSH    ') .AND. (CTX%TYPE(1:4) /= 'ELAS') .AND. (CTX%TYPE /= 'PLOTEL  ') .AND.                                        &
          (CTX%TYPE /= 'USERIN  ') .AND. (CTX%PCOMP_PROPS == 'N')) THEN
         DO I=1,MRMATLC
            DO J=1,NUMMAT                                  ! NUMMAT are num of matls for this elem type (e.g. 4 for TRIA's & QUAD's)
               IF (CTX%INTL_MID(J) /= 0) THEN
                  CTX%EMAT(I,J) = RMATL(CTX%INTL_MID(J),I)
               ENDIF
            ENDDO
         ENDDO
      ENDIF

! Set transverse shear alloawbles to same as in-plane shear allowables for non PCOMP shells. The transverse shear allowables go
! in rows 19 and 20 of EMAT

      IF ((CTX%TYPE(1:5) == 'TRIA3') .OR. (CTX%TYPE(1:5) == 'QUAD4') .OR. (CTX%TYPE == 'TRIA6   ') .OR. (CTX%TYPE == 'QUAD8   ')) THEN
         if (CTX%PCOMP_PROPS == 'N') THEN
            DO I=1,NUMMAT
               IF      (CTX%INTL_MID(I) == 1) THEN
                  CTX%EMAT(19,I) = CTX%EMAT(10,I)
                  CTX%EMAT(20,I) = CTX%EMAT(10,I)
               ELSE IF (CTX%INTL_MID(I) == 2) THEN
                  CTX%EMAT(19,I) = CTX%EMAT(15,I)
                  CTX%EMAT(20,I) = CTX%EMAT(15,I)
               ELSE IF (CTX%INTL_MID(I) == 8) THEN
                  CTX%EMAT(19,I) = CTX%EMAT(15,I)
                  CTX%EMAT(20,I) = CTX%EMAT(15,I)
               ENDIF
            ENDDO
         ENDIF
      ENDIF

! **********************************************************************************************************************************
! Process pin flag data and create array of elem DOF numbers for the DOF's that are pinned. The input pin flag data
! is integer for each G.P. and is stored in EDAT. Call this IPIN(I) for each G.P. and convert this to a list of (up
! to 6 times the no.of elem G.P.'s) DOF numbers for the pinned DOF's. Call this list, DOFPIN.

      DO I=1,CTX%ELDOF
         CTX%DOFPIN(I) = 0
      ENDDO

! Process pin flag data in EDAT

      IF ((CTX%TYPE == 'BAR     ') .OR. (CTX%TYPE == 'BEAM    ')) THEN

         NFLAG = 0

         IF (CTX%ELGP > 2) THEN                                ! IPIN is only dimensioned to 2 so set error

            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(ERR,1953) SUBR_NAME, CTX%ELGP,CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,1953) SUBR_NAME, CTX%ELGP,CTX%TYPE
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            FATAL_ERR = FATAL_ERR + 1

         ELSE

            DO I=1,CTX%ELGP
               IPIN(I) = EDAT(EPNTK+4+I)
               DO J=1,6
                  IREM    = MOD(IPIN(I),10)                ! e.g., if IPIN(I) = 136 then IREM = 6
                  IPIN(I) = FLOOR(DBLE(IPIN(I)/10))        ! e.g., if IPIN(I) = 136 then IPIN(I) is changed to 13
                  IF ((IREM < 0) .OR. (IREM > 6)) THEN
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     WRITE(ERR,1901) CTX%EID,CTX%TYPE
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     WRITE(F06,1901) CTX%EID,CTX%TYPE
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     FATAL_ERR = FATAL_ERR + 1
                  ENDIF
                  IF (IREM > 0) THEN
                     NFLAG = NFLAG + 1
                     CTX%DOFPIN(NFLAG) = IREM + 6*(I-1)
                  ENDIF
               ENDDO
            ENDDO
            IF ((DEBUG(9) > 0) .AND. (NFLAG > 0)) THEN
               IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
               WRITE(F06,*) 'In ELMDAT1: DOFPIN for ',CTX%type,CTX%eid,' is = ',(CTX%dofpin(i),i=1,nflag)
               IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
               WRITE(F06,*)
            ENDIF

         ENDIF

      ENDIF

! **********************************************************************************************************************************
! Get offset data for this elem. This data is in the BAROFF array for BAR, BEAM elems and in BUSHOFF for BUSH elements
! and in RPSHEL array for shell elems. For BUSH, we need ELEM_LEN_12 since the offsets are fractions of this length

! Distance between grids 1 and 2 is:

      CTX%ELEM_LEN_12 = DSQRT( (CTX%XEB(2,1) - CTX%XEB(1,1))*(CTX%XEB(2,1) - CTX%XEB(1,1))                                                             &
                         + (CTX%XEB(2,2) - CTX%XEB(1,2))*(CTX%XEB(2,2) - CTX%XEB(1,2))                                                             &
                         + (CTX%XEB(2,3) - CTX%XEB(1,3))*(CTX%XEB(2,3) - CTX%XEB(1,3)) )
      CTX%HAS_OFFSET = 'N'
      IF (CTX%CAN_ELEM_TYPE_OFFSET == 'Y') THEN

         CTX%OFFDIS = ZERO

         IF      ((CTX%TYPE == 'BAR     ') .OR. (CTX%TYPE == 'BEAM    ')) THEN

            IROW = EDAT(EPNTK + 7)
            IF (IROW > 0) THEN
               CTX%HAS_OFFSET = 'Y'
               CTX%OFFDIS(1,1) = BAROFF(IROW,1)
               CTX%OFFDIS(1,2) = BAROFF(IROW,2)
               CTX%OFFDIS(1,3) = BAROFF(IROW,3)
               CTX%OFFDIS(2,1) = BAROFF(IROW,4)
               CTX%OFFDIS(2,2) = BAROFF(IROW,5)
               CTX%OFFDIS(2,3) = BAROFF(IROW,6)
            ELSE
               CTX%HAS_OFFSET = 'N'
            ENDIF

         ELSE IF (CTX%TYPE(1:4) == 'BUSH') THEN
            IROW = EDAT(EPNTK + 8)
            IF (IROW > 0) THEN
                  IF(CTX%BUSH_OCID == -1) THEN                 ! Offsets are along line GA-GB and use only S
                     IF (CTX%ELEM_LEN_12 >= .0001) THEN
                                                           ! Offsets require an axis, so nonzero length
                        CTX%HAS_OFFSET = 'Y'            ! is needed since we can't use GA-GB when OCID=-1
                        CTX%OFFDIS(1,1) = CTX%ELEM_LEN_12*BUSHOFF(IROW,1)
                        CTX%OFFDIS(1,2) = CTX%ELEM_LEN_12*BUSHOFF(IROW,2)
                        CTX%OFFDIS(1,3) = CTX%ELEM_LEN_12*BUSHOFF(IROW,3)

                        CTX%OFFDIS(2,1) =-CTX%ELEM_LEN_12*(ONE - BUSHOFF(IROW,1))
                        CTX%OFFDIS(2,2) = CTX%ELEM_LEN_12*BUSHOFF(IROW,2)
                        CTX%OFFDIS(2,3) = CTX%ELEM_LEN_12*BUSHOFF(IROW,3)
                     ELSE
                        CTX%HAS_OFFSET = 'N'           ! No axis, no OCID, no offset.
                     END IF
                  ELSE
                                               ! Offsets are 3 dimensional and we can't get OFFDIS for grid GB yet
                     CTX%HAS_OFFSET = 'Y'            ! is required since we can't use GA-GB (OCID=-1)

                     CTX%OFFDIS(1,1) = BUSHOFF(IROW,1)
                     CTX%OFFDIS(1,2) = BUSHOFF(IROW,2)
                     CTX%OFFDIS(1,3) = BUSHOFF(IROW,3)
                                                           ! We can't calc OFFDIS for grid GB if OCID >= 0 until subr ELMGM1_BUSH
                     CTX%OFFDIS(2,1) = CTX%OFFDIS(1,1)             ! So just load grid GA values into OFFDIS for grid GB temporarily
                     CTX%OFFDIS(2,2) = CTX%OFFDIS(1,2)
                     CTX%OFFDIS(2,3) = CTX%OFFDIS(1,3)

                  ENDIF


               DO I=1,MOFFSET                              ! Now set OFFDIS_O to be these original OFFDIS values so we can preserve
                  DO J=1,3                                 ! the original values based on input
                     CTX%OFFDIS_O(I,J) = CTX%OFFDIS(I,J)
                  ENDDO
               ENDDO

            ELSE
               CTX%HAS_OFFSET = 'N'
            ENDIF

         ELSE IF (CTX%TYPE(1:5) == 'TRIA3') THEN

            IROW = EDAT(EPNTK + DEDAT_T3_POFFS_KEY)
            IF (IROW > 0) THEN                             ! Elem has offset. IROW > 0 is the row in PLATEOFF where ZOFFS is
               CTX%HAS_OFFSET = 'Y'
               CTX%ZOFFS = PLATEOFF(IROW)
               IF (CTX%PCOMP_PROPS == 'N') THEN                ! This elem has PSHELL props so OK to have offset
                  CTX%OFFDIS(1,3) = CTX%ZOFFS
                  CTX%OFFDIS(2,3) = CTX%ZOFFS
                  CTX%OFFDIS(3,3) = CTX%ZOFFS
               ELSE                                        ! This elem has PCOMP props so not OK to have offset
                  IF (DABS(CTX%ZOFFS) > 0.D0) THEN
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     WRITE(ERR,1945) CTX%TYPE, CTX%EID, CTX%ZOFFS, PCOMP(CTX%INTL_PID,1)
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     WRITE(F06,1945) CTX%TYPE, CTX%EID, CTX%ZOFFS, PCOMP(CTX%INTL_PID,1)
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     FATAL_ERR = FATAL_ERR + 1
                  ENDIF
               ENDIF
            ELSE
               CTX%HAS_OFFSET = 'N'
               CTX%ZOFFS = ZERO
            ENDIF

         ELSE IF (CTX%TYPE == 'TRIA6   ') THEN

            IROW = EDAT(EPNTK + DEDAT_T6_POFFS_KEY)
            IF (IROW > 0) THEN                             ! Elem has offset. IROW > 0 is the row in PLATEOFF where ZOFFS is
               CTX%HAS_OFFSET = 'Y'
               CTX%ZOFFS = PLATEOFF(IROW)
               IF (CTX%PCOMP_PROPS == 'N') THEN                ! This elem has PSHELL props so OK to have offset
                  CTX%OFFDIS(1:6,3) = CTX%ZOFFS
               ELSE                                        ! This elem has PCOMP props so not OK to have offset
                  IF (DABS(CTX%ZOFFS) > 0.D0) THEN
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     WRITE(ERR,1945) CTX%TYPE, CTX%EID, CTX%ZOFFS, PCOMP(CTX%INTL_PID,1)
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     WRITE(F06,1945) CTX%TYPE, CTX%EID, CTX%ZOFFS, PCOMP(CTX%INTL_PID,1)
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     FATAL_ERR = FATAL_ERR + 1
                  ENDIF
               ENDIF
            ELSE
               CTX%HAS_OFFSET = 'N'
               CTX%ZOFFS = ZERO
            ENDIF

         ELSE IF (CTX%TYPE(1:5) == 'QUAD4') THEN

            IROW = EDAT(EPNTK + DEDAT_Q4_POFFS_KEY)
            IF (IROW > 0) THEN                             ! Elem has offset. IROW > 0 is the row in PLATEOFF where ZOFFS is
               CTX%HAS_OFFSET = 'Y'
               CTX%ZOFFS = PLATEOFF(IROW)
               IF (CTX%PCOMP_PROPS == 'N') THEN                ! This elem has PSHELL props so OK to have offset
                  CTX%OFFDIS(1,3) = CTX%ZOFFS
                  CTX%OFFDIS(2,3) = CTX%ZOFFS
                  CTX%OFFDIS(3,3) = CTX%ZOFFS
                  CTX%OFFDIS(4,3) = CTX%ZOFFS
               ELSE                                        ! This elem has PCOMP props so not OK to have offset
                  IF (DABS(CTX%ZOFFS) > 0.D0) THEN
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     WRITE(ERR,1945) CTX%TYPE, CTX%EID, CTX%ZOFFS, PCOMP(CTX%INTL_PID,1)
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     WRITE(F06,1945) CTX%TYPE, CTX%EID, CTX%ZOFFS, PCOMP(CTX%INTL_PID,1)
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     FATAL_ERR = FATAL_ERR + 1
                  ENDIF
               ENDIF
            ELSE
               CTX%HAS_OFFSET = 'N'
               CTX%ZOFFS = ZERO
            ENDIF

         ELSE IF (CTX%TYPE(1:5) == 'QUAD8') THEN

            IROW = EDAT(EPNTK + DEDAT_Q8_POFFS_KEY)
            IF (IROW > 0) THEN                             ! Elem has offset. IROW > 0 is the row in PLATEOFF where ZOFFS is
               CTX%HAS_OFFSET = 'Y'
               CTX%ZOFFS = PLATEOFF(IROW)
               IF (CTX%PCOMP_PROPS == 'N') THEN                ! This elem has PSHELL props so OK to have offset
                  CTX%OFFDIS(1:8,3) = CTX%ZOFFS                    ! Turned into the normal at each grid by subr MITC8_OFFSET_NORMALS
               ELSE                                        ! This elem has PCOMP props so not OK to have offset
                  IF (DABS(CTX%ZOFFS) > 0.D0) THEN
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     WRITE(ERR,1945) CTX%TYPE, CTX%EID, CTX%ZOFFS, PCOMP(CTX%INTL_PID,1)
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     WRITE(F06,1945) CTX%TYPE, CTX%EID, CTX%ZOFFS, PCOMP(CTX%INTL_PID,1)
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     CTX%NUM_EMG_FATAL_ERRS = CTX%NUM_EMG_FATAL_ERRS + 1
                     IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                     FATAL_ERR = FATAL_ERR + 1
                  ENDIF
               ENDIF
            ELSE
               CTX%HAS_OFFSET = 'N'
               CTX%ZOFFS = ZERO
            ENDIF

         ENDIF

         IF (.NOT. CTX%PRIVATE_WORKSPACE) EOFF(INT_ELEM_ID) = CTX%HAS_OFFSET

! Determine which grids have finite offsets for this element

         DO I=1,CTX%ELGP
            CTX%OFFSET(I) = 'N'
         ENDDO

         DO I=1,CTX%ELGP
            DXI = DABS(CTX%OFFDIS(I,1))
            DYI = DABS(CTX%OFFDIS(I,2))
            DZI = DABS(CTX%OFFDIS(I,3))
            IF ((DXI >= EPS1) .OR. (DYI >= EPS1) .OR. (DZI >= EPS1)) THEN
               CTX%OFFSET(I) = 'Y'
            ENDIF
         ENDDO

      ENDIF

! **********************************************************************************************************************************
! For ELAS elems form the list of G.P. DOF no's that the elem connects to. This is data from the CELAS card and is stored in EDAT

      IF ((CTX%TYPE == 'ELAS1   ') .OR. (CTX%TYPE == 'ELAS2   ')) THEN

         DO I=1,2
            CTX%ELAS_COMP(I) = 0
         ENDDO

         IERROR = 0
         DO I=1,2                                          ! If displ comps on CELAS1,2 entry were blank or 0, change to 1,2
            CTX%ELAS_COMP(I) = EDAT(EPNTK+3+I)                 ! (i.e. ELAS has 2 components of displ)
            IF (CTX%ELAS_COMP(I) == 0) THEN
               CALL GET_GRID_NUM_COMPS ( CTX%BGRID(I), NUM_COMPS, SUBR_NAME )
               IF (NUM_COMPS > 1) THEN
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  CTX%NUM_EMG_FATAL_ERRS  = CTX%NUM_EMG_FATAL_ERRS + 1
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  FATAL_ERR = FATAL_ERR + 1
                  IERROR    = IERROR + 1
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  WRITE(ERR,1950) CTX%TYPE, CTX%EID
                  IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
                  WRITE(F06,1950) CTX%TYPE, CTX%EID
               ELSE
                  CTX%ELAS_COMP(I) = 1
               ENDIF
            ENDIF
         ENDDO
         IF (IERROR > 0) THEN
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            CALL OUTA_HERE ( 'Y' )
         ENDIF

      ELSE IF ((CTX%TYPE == 'ELAS3   ') .OR. (CTX%TYPE == 'ELAS4   ')) THEN

         CTX%ELAS_COMP(1) = 1                                  ! These are the components at the SPOINT, not the cols of the KE matrix
         CTX%ELAS_COMP(2) = 1                                  ! (for cols of the KE matrix, see subr ELAS1, they depend on ELAS_COMP)

      ENDIF

! **********************************************************************************************************************************
! Generate USERIN specific data

      IF (CTX%TYPE == 'USERIN') THEN

         CTX%USERIN_NUM_ACT_GRDS  = EDAT(EPNTK+2)
         CTX%USERIN_NUM_SPOINTS   = EDAT(EPNTK+3)
         CTX%USERIN_CID0          = EDAT(EPNTK+4)
         CTX%USERIN_NUM_BDY_DOF   = EDAT(EPNTK + MEDAT0_CUSERIN + 2*CTX%USERIN_NUM_ACT_GRDS + CTX%USERIN_NUM_SPOINTS)

         USERIN_INDEX_GRID    = EPNTK + MEDAT0_CUSERIN
         USERIN_INDEX_COMP    = EPNTK + MEDAT0_CUSERIN + CTX%USERIN_NUM_ACT_GRDS + CTX%USERIN_NUM_SPOINTS

         CTX%USERIN_IN4_INDEX     = PUSERIN(CTX%INTL_PID,2)

         CTX%USERIN_STIF_MAT_NAME = USERIN_MAT_NAMES(CTX%INTL_PID,1)
         CTX%USERIN_MASS_MAT_NAME = USERIN_MAT_NAMES(CTX%INTL_PID,2)
         CTX%USERIN_LOAD_MAT_NAME = USERIN_MAT_NAMES(CTX%INTL_PID,3)
         CTX%USERIN_RBM0_MAT_NAME = USERIN_MAT_NAMES(CTX%INTL_PID,4)
                                                           ! Calc array of grid num, comp num for the DOF's that elem connects to
         CALL DEALLOCATE_MODEL_STUF ( 'USERIN_ACT_GRDS, USERIN_ACT_COMPS' )
         CALL ALLOCATE_MODEL_STUF   ( 'USERIN_ACT_GRDS, USERIN_ACT_COMPS', SUBR_NAME )
         DO I=1,CTX%USERIN_NUM_ACT_GRDS
            CTX%USERIN_ACT_GRIDS(I) = EDAT(USERIN_INDEX_GRID+I-1)
            CTX%USERIN_ACT_COMPS(I) = EDAT(USERIN_INDEX_COMP+I-1)
         ENDDO

      ENDIF



      RETURN

! **********************************************************************************************************************************
 1822 FORMAT(' *ERROR  1822: ',A,I8,' ON ',A,I8,' IS UNDEFINED')

 1900 FORMAT(' *ERROR  1900: GRID ',I8,' ON ELEMENT ',I8,' TYPE ',A,' NOT  DEFINED')

 1901 FORMAT(' *ERROR  1901: A PIN FLAG ON ELEMENT ',I8,' TYPE ',A,' IS < 0  OR > 6')

 1902 FORMAT(' *ERROR  1902: NO V VECTOR SPECIFIED FOR ',A,I8)

 1915 FORMAT(' *ERROR  1915: MATERIAL PROPERTIES FOR ',A8,' ID = ',I8,' MUST BE DEFINED ON A MAT1 BULK DATA ENTRY')

 1920 FORMAT(' *ERROR  1920: MATERIAL PROPERTIES FOR ',A8,' ID = ',I8,' MUST BE DEFINED ON A MAT1, MAT2 OR MAT8 BULK DATA ENTRY')

 1921 FORMAT(' *ERROR  1921: MATERIAL PROPERTIES FOR ',A8,' ID = ',I8,' MUST BE DEFINED ON A MAT1 BULK DATA ENTRY')

 1945 FORMAT(' *ERROR  1945: ',A,' ELEMENT ',I8,' HAS OFFSET ZOFFS = ',1ES9.2,' SPECIFIED. HOWEVER, IT HAS PROPERTIES DEFINED ON', &
                             ' PCOMP ',I8,'.'                                                                                      &
                      ,/,14X,' ZOFFS CANNOT BE USED FOR SHELL ELEMENTS WITH PCOMP PROPERTIES. USE THE Z0 OPTION ON THE PCOMP')

 1949 FORMAT(' *ERROR  1949: MEMBRANE THICKNESS FOR ',A,I8,' = ',1ES9.2,'. CHECK TM ON PSHELL OR Ti ON CONNECTION ENTRY TO MAKE'   &
                    ,/,14X,' SURE THAT ELEM AVG THICKNESS IS > 0')

 1950 FORMAT(' *ERROR  1950: ',A,I8,' HAS A DISPLACEMENT COMPONENT = 0 (OR BLANK) ON THE CELAS B.D. ENTRY. FOR A PHYSICAL GRID IT',&
                           ' MUST BE AN INTEGER >= 1 AND <= 6')

 1953 FORMAT(' *ERROR  1953: PROGRAMMING ERROR IN SUBROUTINE ',A                                                                   &
                    ,/,14X,' DIMENSION OF ARRAY IPIN IS ONLY 2 BUT MUST BE ',I8,' FOR ELEM TYPE ',A)

 1954 FORMAT(' *ERROR  1954: PROGRAMMING ERROR IN SUBROUTINE ',A                                                                   &
                    ,/,14X,' DIMENSION OF ARRAYS OFFDIS, OFFSET ARE ONLY ',I8,' BUT MUST BE ',I8,' FOR ELEM TYPE ',A)

 1957 FORMAT(' *ERROR  1957: PROGRAMMING ERROR IN SUBROUTINE ',A                                                                   &
                    ,/,14X,' ELEMENT TYPE "',A,'" HAS NUM_SEi = ',I3,' WHICH MUST BE AT LEAST 1 GREATER THAN THE NUMBER OF GRIDS', &
                           ' = ',I3)

 1958 FORMAT(' *ERROR  1958: MATERIAL PROPERTIES FOR ',A8,' ID = ',I8,' MUST BE DEFINED ON A MAT1 OR MAT9 BULK DATA ENTRY')

 1960 FORMAT(' *ERROR  1960: ',A,I8,' MUST HAVE A CID COORD SYSTEM (FIELD 9 OF CBUSH BULK DATA ENTRY) DEFINED WHEN THE 2 GRIDS ARE'&
                                   ,' COINCIDENT. HOWEVER, CID = ',I8)

 1964 FORMAT(' *ERROR  1964: PSOLID ENTRY HAD FIELD FOR IN BLANK WITH ELEMENT TYPE ',A)

 1965 FORMAT(' *ERROR  1965: PSOLID ENTRY HAD FIELD FOR ',A,' = "',A,'" WITH ELEMENT TYPE ',A)

 1967 FORMAT(' *ERROR  1967: PROGRAMMING ERROR IN SUBROUTINE ',A)








99978 format(' Element grid thicknesses for ',a,i8,' (pointer, avg thickness, grid thicknesses)',/,i8,20(1es14.6))

! ##################################################################################################################################

      CONTAINS

! ##################################################################################################################################

      RECURSIVE SUBROUTINE DEBUG_ELMDAT1_FOR_BUSH

      IMPLICIT NONE

      CHARACTER(17*BYTE)              :: CBUSH_MSG(9)

! **********************************************************************************************************************************
      IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
      WRITE(F06,*)
      IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
      WRITE(F06,98720)
      IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
      WRITE(F06,'(A,A,I8,A,I4,A)') ' In ELMDAT1 for ', CTX%type, CTX%eid, ' (EPNTK = ',epntk,')'
      IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
      WRITE(F06,*) '----------------------------------------------'
      CBUSH_MSG(1) = '  elem ID'
      CBUSH_MSG(2) = '  prop ID'
      CBUSH_MSG(3) = '  grid A coords:'
      CBUSH_MSG(4) = '  grid B coords:'
      CBUSH_MSG(5) = '  VVEC_FLAG'
      CBUSH_MSG(6) = '  CID'
      CBUSH_MSG(7) = '  OCID'
      CBUSH_MSG(8) = '  offset flag'
      CBUSH_MSG(9) = '  Location flag'
      DO I=1,2
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,'(A,I2,A,I8,A)') '    EDAT(EPNTK+',I-1,') = ',EDAT(EPNTK+I-1), CBUSH_MSG(I)
      ENDDO
      IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
      WRITE(F06,'(A,I2,A,I8,A,3(1ES14.6))') '    EDAT(EPNTK+',2,') = ',EDAT(EPNTK+2), CBUSH_MSG(3), (RGRID(CTX%BGRID(1),J),J=1,3)
      IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
      WRITE(F06,'(A,I2,A,I8,A,3(1ES14.6))') '    EDAT(EPNTK+',3,') = ',EDAT(EPNTK+3), CBUSH_MSG(4), (RGRID(CTX%BGRID(2),J),J=1,3)
      DO I=5,8
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,'(A,I2,A,I8,A)') '    EDAT(EPNTK+',I-1,') = ',EDAT(EPNTK+I-1), CBUSH_MSG(I)
      ENDDO
      IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
      WRITE(F06,*)

      IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
      WRITE(F06,'(A,2I14,A14)') '    VVEC_FLAG, CID, GET_VVEC                = ', VVEC_FLAG, ACID, GET_VVEC

      IF (VVEC_FLAG < 0) THEN
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,'(A,I8,A,3(1ES14.6))') '    VVEC in input coord system ',acid,'     = ', (VVEC(IVVEC,J),J=1,3)
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,'(A,3(1ES14.6))') '    VVEC in basic coords                    = ', (VV(J),J=1,3)
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,*)
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,'(A,3(1ES14.6))') '    XEB basic sys coords of origin of VVEC  = ', (CTX%XEB(1     ,J),j=1,3)
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,'(A,3(1ES14.6))') '    XEB basic sys coords of end    of VVEC  = ', (CTX%XEB(CTX%ELGP+1,J),j=1,3)
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,*)
      ENDIF

      IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
      WRITE(F06,*)
      IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
      WRITE(F06,98799)
      IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
      WRITE(F06,*)

! **********************************************************************************************************************************
98720 FORMAT(' __________________________________________________________________________________________________________________',&
             '_________________'                                                                                               ,//,&
             ' ::::::::::::::::::::::::::::::::::::::::::START DEBUG(110) OUTPUT FROM SUBROUTINE ELMDAT1:::::::::::::::::::::::::',&
             ':::::::::::::::::',/)

98799 FORMAT(' :::::::::::::::::::::::::::::::::::::::::::END DEBUG(110) OUTPUT FROM SUBROUTINE ELMDAT1::::::::::::::::::::::::::',&
             ':::::::::::::::::'                                                                                                ,/,&
             ' __________________________________________________________________________________________________________________',&
             '_________________',/)

! **********************************************************************************************************************************

      END SUBROUTINE DEBUG_ELMDAT1_FOR_BUSH

      END SUBROUTINE ELMDAT1



      RECURSIVE SUBROUTINE ELMDAT2 ( CTX, INT_ELEM_ID, OPT, WRITE_WARN )
      USE ELEMENT_WORKSPACE, ONLY : ELEMENT_CONTEXT

! Generates small arrays of elem data, for use by subroutine EMG, one elem at a time for all elems. Arrays generated are:

!   DT (1 elem temperatures) and PRESS (1 element pressure load)

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG
      USE IOUNT1, ONLY                :  WRT_ERR
      USE SCONTR, ONLY                :  BLNK_SUB_NAM, LPDAT, MPRESS, MDT, MTDAT_TEMPRB, NSUB, NTSUB
      USE TIMDAT, ONLY                :  TSEC
      USE CONSTANTS_1, ONLY           :  ZERO, QUARTER, THIRD
      USE MODEL_STUF, ONLY            :  ETYPE, GTEMP, PDATA, PPNT, PTYPE, TDATA, TPNT

      USE DATE_TIME_UTILS, ONLY       :  OURTIM

      IMPLICIT NONE
      TYPE(ELEMENT_CONTEXT), INTENT(INOUT) :: CTX

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)), PARAMETER :: SUBR_NAME = 'ELMDAT2'
      CHARACTER(LEN=*), INTENT(IN)    :: OPT(6)            ! Array of EMG option indicators
      CHARACTER(LEN=*), INTENT(IN)    :: WRITE_WARN        ! If 'Y" write warning messages, otherwise do not

      INTEGER(LONG), INTENT(IN)       :: INT_ELEM_ID       ! Internal element ID for which
      INTEGER(LONG)                   :: I,J               ! DO loop indices
      INTEGER(LONG)                   :: IPPN              ! A pointer into array PPNT
      INTEGER(LONG)                   :: ITPN              ! A pointer into array TPNT




! **********************************************************************************************************************************
      CTX%TYPE = ETYPE(INT_ELEM_ID)

! ELGP is the number of G.P.'s for this elem. Call GET_ELGP to find out how many grids there are for elem type TYPE

      CALL GET_ELGP ( CTX, INT_ELEM_ID )
      IF (CTX%REQUIRES_SERIAL) RETURN

! **********************************************************************************************************************************
! Generate DT temp array for this elem if OPT(2) or OPT(3) says to. Need to calc DT for OPT(3) since SEi stress arrays use DT
! The temp data may be on G.P. temp cards or elem. cards.
! The G.P. temperature data is stored in GTEMP and the element temperature data in TDATA (with TPNT pointer array). These arrays
! have been generated in an earlier subr (TEMPERATURE_DATA_PROC)

      IF ((OPT(2) == 'Y') .OR. (OPT(3) == 'Y') .OR. (OPT(6) == 'Y')) THEN

         CTX%DT = ZERO

         IF (NTSUB > 0) THEN

            IF ((CTX%TYPE(1:4) /= 'ELAS') .OR. (CTX%TYPE /= 'USERIN  ') .OR. (CTX%TYPE /= 'BUSH    ')) THEN
                                                           ! Num of entries on element temp. card is 6 if BAR/BEAM and 2 otherwise
               DO J=1,NTSUB                                ! Calculate DT in 1 of 2 ways, depending on where element temps located
                  ITPN = TPNT(INT_ELEM_ID,J)
                  IF (ITPN /= 0) THEN                      ! Temperatures are on elem temp cards

                     IF ((CTX%TYPE == 'ROD     ') .OR. (CTX%TYPE == 'BAR     ') .OR. (CTX%TYPE == 'BEAM    ') .OR. (CTX%TYPE == 'USER1   ')) THEN
                        DO I=1,MTDAT_TEMPRB
                           CTX%DT(I,J) = TDATA(ITPN-1+I)
                        ENDDO
                     ELSE
                        DO I=1,CTX%ELGP
                           CTX%DT(I,J) = TDATA(ITPN)
                        ENDDO
                        CTX%DT(CTX%ELGP+1,J) = TDATA(ITPN+1)
                     ENDIF

                  ELSE                                     ! Temperatures are on grid cards

                     DO I=1,CTX%ELGP
                        CTX%DT(I,J) = GTEMP(CTX%BGRID(I),J)
                     ENDDO

                  ENDIF

               ENDDO

            ENDIF

         ENDIF

      ENDIF

! **********************************************************************************************************************************
! Generate PRESS pressure array for this element if OPT(5) says to. The pressure data was on elem pressure B.D. cards and
! has been transferred to arrays PPNT, PDATA by an earlier subr (PRESSURE_DATA_PROC)

      IF (OPT(5) == 'Y') THEN

         IF (LPDAT > 0) THEN

            CTX%PRESS = ZERO

            IF ((CTX%TYPE(1:5) == 'TRIA3') .OR. (CTX%TYPE(1:5) == 'QUAD4') .OR. (CTX%TYPE == 'TRIA6   ') .OR. (CTX%TYPE == 'QUAD8   ')) THEN

               DO I=1,NSUB                                 ! PTYPE is tested for each S/C since the entry type can differ by S/C
                  IPPN = PPNT(INT_ELEM_ID,I)
                  IF (IPPN /= 0) THEN
                     IF      (PTYPE(INT_ELEM_ID,I) == '1') THEN
                        CTX%PRESS(3,I) = PDATA(IPPN)
                        CTX%PRESS(4:7,I) = PDATA(IPPN)
                     ELSE IF (PTYPE(INT_ELEM_ID,I) == '3') THEN
                        CTX%PRESS(3,I) = THIRD*( PDATA(IPPN) + PDATA(IPPN+1) + PDATA(IPPN+2) )
                        CTX%PRESS(4:6,I) = PDATA(IPPN:IPPN+2)  ! Corner pressures, used by MITC3 to integrate a varying pressure
                     ELSE IF (PTYPE(INT_ELEM_ID,I) == '4') THEN
                        CTX%PRESS(3,I) = QUARTER*( PDATA(IPPN) + PDATA(IPPN+1) + PDATA(IPPN+2) + PDATA(IPPN+3) )
                        CTX%PRESS(4:7,I) = PDATA(IPPN:IPPN+3)  ! Corner pressures, used by MITC4 to integrate a varying pressure
                     ENDIF
                  ENDIF
               ENDDO

            ELSE IF ((CTX%TYPE(1:4) == 'HEXA') .OR. (CTX%TYPE(1:5) == 'PENTA') .OR. (CTX%TYPE(1:5) == 'TETRA')) THEN

               DO I=1,NSUB
                  IPPN = PPNT(INT_ELEM_ID,I)
                  IF (IPPN /= 0) THEN
                     IF      (PTYPE(INT_ELEM_ID,I) == '3') THEN
                        CTX%PRESS(3,I) = THIRD*( PDATA(IPPN) + PDATA(IPPN+1) + PDATA(IPPN+2) )
                     ELSE IF (PTYPE(INT_ELEM_ID,I) == '4') THEN
                        CTX%PRESS(3,I) = QUARTER*( PDATA(IPPN) + PDATA(IPPN+1) + PDATA(IPPN+2) + PDATA(IPPN+3) )
                     ENDIF
                  ENDIF
               ENDDO

            ENDIF

         ENDIF

      ENDIF



      RETURN

! **********************************************************************************************************************************

      END SUBROUTINE ELMDAT2

   END MODULE ELEMENT_DATA_GATHERING
