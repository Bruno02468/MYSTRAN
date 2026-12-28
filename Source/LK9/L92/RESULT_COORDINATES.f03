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

   MODULE RESULT_COORDINATES

      USE ELEMENT_WORKSPACE, ONLY : DEFER_ELEMENT_DIAGNOSTIC
   IMPLICIT NONE

   PRIVATE

   PUBLIC :: ELMDIS, ELMDIS_PLY, TRANSFORM_NODE_FORCES, TRANSFORM_SHELL_STR, STR_TENSOR_TRANSFORM

   CONTAINS

      RECURSIVE SUBROUTINE ELMDIS ( CTX )
      USE ELEMENT_WORKSPACE, ONLY : ELEMENT_CONTEXT

! Get displs for one element, one subcase from list of all displ's (in UG_COL). Transform them to local elem coords.

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE
      USE IOUNT1, ONLY                :  WRT_ERR, ERR, F06
      USE SCONTR, ONLY                :  BLNK_SUB_NAM, FATAL_ERR, INT_SC_NUM, meldof, MELGP, NCORD, NGRID
      USE TIMDAT, ONLY                :  TSEC
      USE CONSTANTS_1, ONLY           :  ZERO
      USE DOF_TABLES, ONLY            :  TDOF, TDOF_ROW_START
      USE MODEL_STUF, ONLY            :  GRID, CORD, GRID_ID, SCNUM
      USE COL_VECS, ONLY              :  UG_COL
      USE DEBUG_PARAMETERS, ONLY      :  DEBUG

      USE DOF_ARRAY_INDEXING, ONLY    :  GET_ARRAY_ROW_NUM, GET_GRID_NUM_COMPS
      USE DOF_NUMBERING, ONLY         :  TDOF_COL_NUM
      USE VECTOR_GEOMETRY, ONLY       :  GEN_T0L
      USE MATERIAL_MATRIX_TRANSFER, ONLY:  MATGET, MATPUT
      USE FULL_MATRIX_ALGEBRA, ONLY   :  MATMULT_FFF

      IMPLICIT NONE
      TYPE(ELEMENT_CONTEXT), INTENT(INOUT) :: CTX

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'ELMDIS'

      INTEGER(LONG)                   :: G_SET_COL         ! Col number in TDOF where the G-set DOF's exist
      INTEGER(LONG)                   :: GDOF              ! G-set DOF number
      INTEGER(LONG)                   :: GLOBAL_CID        ! Global coord. sys. ID for a grid (BGRID(i)) of the element
      INTEGER(LONG)                   :: I,J               ! DO loop indices
      INTEGER(LONG)                   :: I1,I2             ! Calculated indices in arrays
      INTEGER(LONG)                   :: ICORD             ! Internal coord. system corresponding to GLOBAL_CID
      INTEGER(LONG)                   :: IGRID             ! Internal grid ID
      INTEGER(LONG), PARAMETER        :: NCOLA     = 3     ! An input to subr MATMULT_FFF called herein
      INTEGER(LONG), PARAMETER        :: NCOLB     = 1     ! An input to subr MATMULT_FFF called herein
      INTEGER(LONG), PARAMETER        :: NROWA     = 3     ! An input to subr MATMULT_FFF called herein
      INTEGER(LONG), PARAMETER        :: NROW      = 3     ! An input to subr MATPUT, MATGET called herein
      INTEGER(LONG), PARAMETER        :: NCOL      = 1     ! An input to subr MATPUT, MATGET called herein
      INTEGER(LONG)                   :: NUM_COMPS         ! Either 6 or 1 depending on whether grid is a physical grid or a SPOINT
      INTEGER(LONG)                   :: PROW              ! An input to subr MATPUT, MATGET called herein
      INTEGER(LONG), PARAMETER        :: PCOL      = 1     ! An input to subr MATPUT, MATGET called herein
      INTEGER(LONG)                   :: ROW_NUM_START     ! DOF number where TDOF data begins for a grid
      INTEGER(LONG)                   :: TDOF_ROW          ! Row no. in array TDOF to find GDOF DOF number


      REAL(DOUBLE)                    :: U_OFF(3)          ! Offset translations of one node (plate offsets)
      REAL(DOUBLE)                    :: DXI               ! An offset distance in direction 1
      REAL(DOUBLE)                    :: DYI               ! An offset distance in direction 2
      REAL(DOUBLE)                    :: DZI               ! An offset distance in direction 3
      REAL(DOUBLE)                    :: T0G(3,3)          ! Coord transformation matrix - basic to global
      REAL(DOUBLE)                    :: DUM1(3),DUM2(3)   ! Dummy arrays needed in transforming from global to basic coords
      REAL(DOUBLE)                    :: THETAD,PHID       ! Returns from subr GEN_T0L (not used here)


! **********************************************************************************************************************************
! Initialize

      DO I=1,MELDOF
         CTX%UEL(I) = ZERO
         CTX%UEB(I) = ZERO
         CTX%UEG(I) = ZERO
         CTX%UGG(I) = ZERO
      ENDDO

! Get displs for the grid points for this elem. AGRID(i) contains the actual grid point no's and BGRID(i) contains
! the internal grid point no's for this elem. These are generated in subroutine ELMDAT called by EMG
! called by OFP3 prior to this call. The grid point displ's in global coord's are in array UG_COL created in LINK9.
! This elems grid point displ's in global coord's, UGG, are gotten from UG_COL.

      I2 = 0
      DO I=1,CTX%ELGP
!        CALL CALC_TDOF_ROW_NUM ( AGRID(I), ROW_NUM_START, 'N' )
         CALL GET_ARRAY_ROW_NUM ( 'GRID_ID', SUBR_NAME, NGRID, GRID_ID, CTX%AGRID(I), IGRID )
         ROW_NUM_START = TDOF_ROW_START(IGRID)
         CALL GET_GRID_NUM_COMPS ( CTX%BGRID(I), NUM_COMPS, SUBR_NAME )
         DO J=1,NUM_COMPS
            CALL TDOF_COL_NUM ( 'G ', G_SET_COL )
            TDOF_ROW = ROW_NUM_START + J - 1               ! TDOF has rows in grid point numerical order
            GDOF = TDOF(TDOF_ROW,G_SET_COL)                ! This is the G-set DOF for BGRID(I), component J
            I2 = I2 + 1
            CTX%UGG(I2) = UG_COL(GDOF)
         ENDDO
      ENDDO

      IF (DEBUG(56) > 0) THEN
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,5000)
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,5001) TRIM(CTX%TYPE), CTX%EID, SCNUM(INT_SC_NUM)
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,*)
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,5101)
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,5002) ' UGG FOR G.P. ', CTX%AGRID(1), ':       ', (CTX%UGG(I),I=1, 6)
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,5002) ' UGG FOR G.P. ', CTX%AGRID(2), ':       ', (CTX%UGG(I),I=7,12)
         IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
         WRITE(F06,*)
      ENDIF
                                                           ! For all but ELAS, USERIN there is a 3 step process to get UEL from UGG
      IF ((CTX%TYPE(1:4) /= 'ELAS') .AND. (CTX%TYPE /= 'USERIN  ')) THEN

!        ---------------------------------------------------------------------------------------------------------------------------
         I2 = 0                                            ! (1) Transform global displs at grids to global displs at elem nodes
         DO I=1,CTX%ELGP                                          ! First assume no offset at this node
            CALL GET_GRID_NUM_COMPS ( CTX%BGRID(I), NUM_COMPS, SUBR_NAME )
            DO J=1,NUM_COMPS
               I2 = I2 + 1
               CTX%UEG(I2) = CTX%UGG(I2)
            ENDDO
            IF (CTX%CAN_ELEM_TYPE_OFFSET == 'Y') THEN
               IF ((CTX%TYPE /= 'BUSH    ') .AND. (CTX%TYPE(1:5) /= 'TRIA3') .AND. (CTX%TYPE(1:5) /= 'QUAD4') .AND. (CTX%TYPE(1:5) /= 'TRIA6') .AND.      &
                   (CTX%TYPE(1:5) /= 'QUAD8')) THEN
                                                           !     BUSH local axes are et the grids, not at the BUSH location.
                                                           !     TRIA3/QUAD4 offsets (ZOFFS) are along the element normal, in
                                                           !     local element coords: they are applied in step (4) below
                  IF (CTX%OFFSET(I) == 'Y') THEN               !     Elem is offset at this node so transform UGG to UEG
                     DXI = CTX%OFFDIS(I,1)
                     DYI = CTX%OFFDIS(I,2)
                     DZI = CTX%OFFDIS(I,3)
                     PROW = 6*(I-1) + 1
                     CTX%UEG(PROW)   = CTX%UGG(PROW)                     + DZI*CTX%UGG(PROW+4) - DYI*CTX%UGG(PROW+5)
                     CTX%UEG(PROW+1) = CTX%UGG(PROW+1) - DZI*CTX%UGG(PROW+3)                   + DXI*CTX%UGG(PROW+5)
                     CTX%UEG(PROW+2) = CTX%UGG(PROW+2) + DYI*CTX%UGG(PROW+3) - DXI*CTX%UGG(PROW+4)
                     CTX%UEG(PROW+3) = CTX%UGG(PROW+3)
                     CTX%UEG(PROW+4) = CTX%UGG(PROW+4)
                     CTX%UEG(PROW+5) = CTX%UGG(PROW+5)
                  ENDIF
               ENDIF
            ENDIF
         ENDDO

         IF (DEBUG(56) > 0) THEN
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,5102)
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,5002) ' UEG for G.P. ', CTX%AGRID(1), ':       ', (CTX%UEG(I),I=1, 6)
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,5002) ' UEG for G.P. ', CTX%AGRID(2), ':       ', (CTX%UEG(I),I=7,12)
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,*)
         ENDIF

!        ---------------------------------------------------------------------------------------------------------------------------
         I2 = 0                                            ! (2) Transform from global (UEG) to basic (UEB) coords at elem nodes
         DO I=1,CTX%ELGP
            GLOBAL_CID = GRID(CTX%BGRID(I),3)                  !     GLOBAL_CID local coord sys exists. It was checked in CORD_PROC
            IF (GLOBAL_CID /= 0) THEN                      !     If global is not basic, do coord transformation
               DO J=1,NCORD
                  IF (CORD(J,2) == GLOBAL_CID) THEN
                     ICORD = J                             !     ICORD is the internal coord. sys. ID corresponding to GLOBAL_CID
                     EXIT
                  ENDIF
               ENDDO
               CALL GEN_T0L ( CTX%BGRID(I), ICORD, THETAD, PHID, T0G )
               DO J=1,2
                  PROW = 6*(I-1) + 1 + 3*(J-1)
                  CALL MATGET ( CTX%UEG,  6*MELGP, 1, PROW, PCOL, NROW, NCOL, DUM1 )
                  CALL MATMULT_FFF ( T0G, DUM1, NROWA, NCOLA, NCOLB, DUM2 )
                  CALL MATPUT ( DUM2, 6*MELGP, 1, PROW, PCOL, NROW, NCOL, CTX%UEB )
               ENDDO
               I2 = I2 + NUM_COMPS
            ELSE                                           ! If global is basic, get UEB terms directly from UEG
               CALL GET_GRID_NUM_COMPS ( CTX%BGRID(I), NUM_COMPS, SUBR_NAME )
               DO J=1,NUM_COMPS
                  I2 = I2 + 1
                  CTX%UEB(I2) = CTX%UEG(I2)
               ENDDO
            ENDIF
         ENDDO

         IF (DEBUG(56) > 0) THEN
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,5103)
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,5002) ' UEB for G.P. ', CTX%AGRID(1), ':       ', (CTX%UEB(I),I=1, 6)
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,5002) ' UEB for G.P. ', CTX%AGRID(2), ':       ', (CTX%UEB(I),I=7,12)
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,*)
         ENDIF

!        ---------------------------------------------------------------------------------------------------------------------------
         DO I=1,2*CTX%ELGP                                     ! (3) Transform from basic (UEB) to local (UEL) elem coords at elem nodes
            I1 = 3*I - 2
            CTX%UEL(I1)   = CTX%TE(1,1)*CTX%UEB(I1)+ CTX%TE(1,2)*CTX%UEB(I1+1)+ CTX%TE(1,3)*CTX%UEB(I1+2)
            CTX%UEL(I1+1) = CTX%TE(2,1)*CTX%UEB(I1)+ CTX%TE(2,2)*CTX%UEB(I1+1)+ CTX%TE(2,3)*CTX%UEB(I1+2)
            CTX%UEL(I1+2) = CTX%TE(3,1)*CTX%UEB(I1)+ CTX%TE(3,2)*CTX%UEB(I1+1)+ CTX%TE(3,3)*CTX%UEB(I1+2)
         ENDDO

         IF ((CTX%TYPE(1:5) == 'TRIA3') .OR. (CTX%TYPE(1:5) == 'QUAD4') .OR. (CTX%TYPE(1:5) == 'TRIA6') .OR. (CTX%TYPE(1:5) == 'QUAD8')) THEN
            IF (CTX%CAN_ELEM_TYPE_OFFSET == 'Y') THEN          ! (4) Plate offsets: OFFDIS is in local element coords (ZOFFS along
               DO I=1,CTX%ELGP                                 !     the element normal), so offset UEL in local coords
                  IF (CTX%OFFSET(I) == 'Y') THEN
                     DXI = CTX%OFFDIS(I,1)
                     DYI = CTX%OFFDIS(I,2)
                     DZI = CTX%OFFDIS(I,3)
                     PROW = 6*(I-1) + 1
                     U_OFF(1) = CTX%UEL(PROW)   + DZI*CTX%UEL(PROW+4) - DYI*CTX%UEL(PROW+5)
                     U_OFF(2) = CTX%UEL(PROW+1) - DZI*CTX%UEL(PROW+3) + DXI*CTX%UEL(PROW+5)
                     U_OFF(3) = CTX%UEL(PROW+2) + DYI*CTX%UEL(PROW+3) - DXI*CTX%UEL(PROW+4)
                     CTX%UEL(PROW)   = U_OFF(1)
                     CTX%UEL(PROW+1) = U_OFF(2)
                     CTX%UEL(PROW+2) = U_OFF(3)
                  ENDIF
               ENDDO
            ENDIF
         ENDIF

         IF (DEBUG(56) > 0) THEN
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,5104)
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,5002) ' UEL for G.P. ', CTX%AGRID(1), ':       ', (CTX%UEL(I),I=1, 6)
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,5002) ' UEL for G.P. ', CTX%AGRID(2), ':       ', (CTX%UEL(I),I=7,12)
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,*)
            IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
            WRITE(F06,5000)
         ENDIF

      ELSE                                                 ! ELAS, USERIN have stiff, etc, in global coords so UEL = UGG

         DO I=1,CTX%ELDOF
            CTX%UEG(I) = CTX%UGG(I)
            CTX%UEB(I) = CTX%UGG(I)
            CTX%UEL(I) = CTX%UGG(I)
         ENDDO

      ENDIF

      IF (DEBUG(109) > 0) THEN
         CALL DEBUG_ELMDIS
      ENDIF



      RETURN

! **********************************************************************************************************************************

 5000 FORMAT('=============================================================================================================',/)

 5001 FORMAT(23X, 'S U B R O U T I N E   ELMDIS   F O R   ',A,I8,', S/C ',I8)

 5002 FORMAT(A,I3,A,12ES14.6)

 5101 FORMAT(' Displacements at grids in global coords',/,' ---------------------------------------')

 5102 FORMAT(' Displacements at elem nodes in global coords',/,' --------------------------------------------')

 5103 FORMAT(' Displacements at elem nodes in basic coords',/,' -------------------------------------------')

 5104 FORMAT(' Displacements at elem nodes in local elem coords',/,' ------------------------------------------------')


! ##################################################################################################################################

      CONTAINS

! ##################################################################################################################################

      RECURSIVE SUBROUTINE DEBUG_ELMDIS

      IMPLICIT NONE

! **********************************************************************************************************************************

      I2 = 0
      DO I=1,CTX%ELGP
         ROW_NUM_START = TDOF_ROW_START(IGRID)
         CALL GET_GRID_NUM_COMPS ( CTX%BGRID(I), NUM_COMPS, SUBR_NAME )
         DO J=1,NUM_COMPS
            CALL TDOF_COL_NUM ( 'G ', G_SET_COL )
            TDOF_ROW = ROW_NUM_START + J - 1
            GDOF = TDOF(TDOF_ROW,G_SET_COL)
            I2 = I2 + 1
         ENDDO
      ENDDO

      I2 = 0
      DO I=1,CTX%ELGP
         CALL GET_GRID_NUM_COMPS ( CTX%BGRID(I), NUM_COMPS, SUBR_NAME )
         DO J=1,NUM_COMPS
            I2 = I2 + 1
         ENDDO
      ENDDO

      I2 = 0
      DO I=1,CTX%ELGP
         CALL GET_GRID_NUM_COMPS ( CTX%BGRID(I), NUM_COMPS, SUBR_NAME )
         DO J=1,NUM_COMPS
            I2 = I2 + 1
         ENDDO
      ENDDO

      I2 = 0
      DO I=1,CTX%ELGP
         CALL GET_GRID_NUM_COMPS ( CTX%BGRID(I), NUM_COMPS, SUBR_NAME )
         DO J=1,NUM_COMPS
            I2 = I2 + 1
         ENDDO
      ENDDO

! **********************************************************************************************************************************








! **********************************************************************************************************************************

      END SUBROUTINE DEBUG_ELMDIS

      END SUBROUTINE ELMDIS


      RECURSIVE SUBROUTINE ELMDIS_PLY ( CTX )
      USE ELEMENT_WORKSPACE, ONLY : ELEMENT_CONTEXT

! Get displs for one ply, or lamina, of a multi-ply element given the UG displs for the overall element (i.e. at the mid plane of
! the laminate). Result goes back into UEL

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE
      USE IOUNT1, ONLY                :  f06
      USE SCONTR, ONLY                :  BLNK_SUB_NAM
      USE CONSTANTS_1, ONLY           :  CONV_DEG_RAD
      USE TIMDAT, ONLY                :  TSEC

      IMPLICIT NONE
      TYPE(ELEMENT_CONTEXT), INTENT(INOUT) :: CTX

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'ELMDIS_PLY'

      INTEGER(LONG)                   :: I,j               ! DO loop index


      REAL(DOUBLE)                    :: DUM(6*CTX%ELGP)       ! Intermediate variable in the calculation of UEL for the ply



! **********************************************************************************************************************************
      DO I=1,CTX%ELGP
         DUM(6*(I-1)+1) = CTX%UEL(6*(I-1)+1) + CTX%ZPLY*CTX%UEL(6*(I-1)+5)
         DUM(6*(I-1)+2) = CTX%UEL(6*(I-1)+2) - CTX%ZPLY*CTX%UEL(6*(I-1)+4)
         DUM(6*(I-1)+3) = CTX%UEL(6*(I-1)+3)
         DUM(6*(I-1)+4) = CTX%UEL(6*(I-1)+4)
         DUM(6*(I-1)+5) = CTX%UEL(6*(I-1)+5)
         DUM(6*(I-1)+6) = CTX%UEL(6*(I-1)+6)
      ENDDO

      DO I=1,CTX%ELDOF
         CTX%UEL(I) = DUM(I)
      ENDDO




      RETURN

! **********************************************************************************************************************************

! **********************************************************************************************************************************

      END SUBROUTINE ELMDIS_PLY


      SUBROUTINE TRANSFORM_NODE_FORCES ( COORD_SYS )
      USE ELEMENT_WORKSPACE, ONLY : SERIAL_ELEMENT

! Converts node forces for all elements from local to global or local to basic coords. The local to basic transformation is done
! every time this subr is called since that transformation must be done if either basic global is the final system anyway.

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE
      USE IOUNT1, ONLY                :  WRT_ERR, ERR, F06
      USE SCONTR, ONLY                :  BLNK_SUB_NAM, MELGP, NCORD
      USE TIMDAT, ONLY                :  TSEC
      USE CONSTANTS_1, ONLY           :  ZERO
      USE MODEL_STUF, ONLY            :  GRID, CORD

      USE VECTOR_GEOMETRY, ONLY       :  GEN_T0L
      USE MATERIAL_MATRIX_TRANSFER, ONLY:  MATGET, MATPUT
      USE FULL_MATRIX_ALGEBRA, ONLY   :  MATMULT_FFF_T

      IMPLICIT NONE

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'TRANSFORM_NODE_FORCES'
      CHARACTER(LEN=*), INTENT(IN)    :: COORD_SYS         ! 'B" for basic, 'G' for global

      INTEGER(LONG)                   :: GLOBAL_CID        ! Global coord. sys. ID for a grid (BGRID(i)) of the element
      INTEGER(LONG)                   :: I,J               ! DO loop indices
      INTEGER(LONG)                   :: I1                ! Calculated displ component no's for ELAS elems
      INTEGER(LONG)                   :: ICORD             ! Internal coord. system corresponding to GLOBAL_CID
      INTEGER(LONG)                   :: NROWS             ! DO loop limits when calculating elem nodal or engr forces
      INTEGER(LONG), PARAMETER        :: NCOLA     = 3     ! An input to subr MATMULT_FFF called herein
      INTEGER(LONG), PARAMETER        :: NCOLB     = 1     ! An input to subr MATMULT_FFF called herein
      INTEGER(LONG), PARAMETER        :: NROWA     = 3     ! An input to subr MATMULT_FFF called herein
      INTEGER(LONG), PARAMETER        :: NROW      = 3     ! An input to subr MATPUT, MATGET called herein
      INTEGER(LONG), PARAMETER        :: NCOL      = 1     ! An input to subr MATPUT, MATGET called herein
      INTEGER(LONG)                   :: PROW              ! An input to subr MATPUT, MATGET called herein
      INTEGER(LONG), PARAMETER        :: PCOL      = 1     ! An input to subr MATPUT, MATGET called herein


      REAL(DOUBLE)                    :: DXI               ! An offset distance in direction 1
      REAL(DOUBLE)                    :: DYI               ! An offset distance in direction 2
      REAL(DOUBLE)                    :: DZI               ! An offset distance in direction 3
      REAL(DOUBLE)                    :: T0G(3,3)          ! Coord transformation matrix - basic to global
      REAL(DOUBLE)                    :: DUM1(3)           ! Dummy arrays needed in transforming from global to basic coords
      REAL(DOUBLE)                    :: DUM2(3)           ! Dummy arrays needed in transforming from global to basic coords
      REAL(DOUBLE)                    :: DUM3(SERIAL_ELEMENT%ELDOF)       ! Dummy arrays needed in transforming from global to basic coords
      REAL(DOUBLE)                    :: THETAD,PHID       ! Returns from subr GEN_T0L (not used here)



! **********************************************************************************************************************************
      NROWS = SERIAL_ELEMENT%ELDOF

      DO I=1,NROWS
         SERIAL_ELEMENT%PEB(I) = ZERO
         SERIAL_ELEMENT%PEG(I) = ZERO
      ENDDO

      IF ((SERIAL_ELEMENT%TYPE(1:4) /= 'ELAS') .AND. (SERIAL_ELEMENT%TYPE /= 'USERIN  ')) THEN
                                                           ! (1) Transform from local to basic. Use TE transpose to get PEB from PEL
         DO I=1,2*SERIAL_ELEMENT%ELGP
            I1 = 3*I - 2
            SERIAL_ELEMENT%PEB(I1)   = SERIAL_ELEMENT%TE(1,1)*SERIAL_ELEMENT%PEL(I1)+ SERIAL_ELEMENT%TE(2,1)*SERIAL_ELEMENT%PEL(I1+1)+ SERIAL_ELEMENT%TE(3,1)*SERIAL_ELEMENT%PEL(I1+2)
            SERIAL_ELEMENT%PEB(I1+1) = SERIAL_ELEMENT%TE(1,2)*SERIAL_ELEMENT%PEL(I1)+ SERIAL_ELEMENT%TE(2,2)*SERIAL_ELEMENT%PEL(I1+1)+ SERIAL_ELEMENT%TE(3,2)*SERIAL_ELEMENT%PEL(I1+2)
            SERIAL_ELEMENT%PEB(I1+2) = SERIAL_ELEMENT%TE(1,3)*SERIAL_ELEMENT%PEL(I1)+ SERIAL_ELEMENT%TE(2,3)*SERIAL_ELEMENT%PEL(I1+1)+ SERIAL_ELEMENT%TE(3,3)*SERIAL_ELEMENT%PEL(I1+2)
         ENDDO

         IF (COORD_SYS == 'G') THEN                        ! (2) Transform from basic to global if output is to be in global

            DO I=1,SERIAL_ELEMENT%ELGP
               GLOBAL_CID = GRID(SERIAL_ELEMENT%BGRID(I),3)               !     GLOBAL_CID local coord system exists. It was checked in CORD_PROC.
               IF (GLOBAL_CID /= 0) THEN                   !     If global is not basic, do coord transformation
                  DO J=1,NCORD
                     IF (CORD(J,2) == GLOBAL_CID) THEN
                        ICORD = J                          !     ICORD is the internal coord. sys. ID corresponding to GLOBAL_CID
                        EXIT
                     ENDIF
                  ENDDO
                  CALL GEN_T0L ( SERIAL_ELEMENT%BGRID(I), ICORD, THETAD, PHID, T0G )
                  DO J=1,2
                     PROW = 6*(I-1) + 1 + 3*(J-1)
                     CALL MATGET ( SERIAL_ELEMENT%PEB,  6*MELGP, 1, PROW, PCOL, NROW, NCOL, DUM1 )
                     CALL MATMULT_FFF_T ( T0G, DUM1, NROWA, NCOLA, NCOLB, DUM2 )
                     CALL MATPUT ( DUM2, 6*MELGP, 1, PROW, PCOL, NROW, NCOL, SERIAL_ELEMENT%PEG )
                  ENDDO
               ELSE                                        !     If global is basic, get PEB terms directly from PEG
                  PROW = 6*(I-1) + 1
                  DO J=1,6
                     SERIAL_ELEMENT%PEG(PROW+J-1) = SERIAL_ELEMENT%PEB(PROW+J-1)
                  ENDDO
               ENDIF
            ENDDO

         ENDIF

      ELSE

         DO I=1,SERIAL_ELEMENT%ELDOF
            SERIAL_ELEMENT%PEG(I) = SERIAL_ELEMENT%PEL(I)
            SERIAL_ELEMENT%PEB(I) = SERIAL_ELEMENT%PEL(I)
         ENDDO

      ENDIF

! Transform element loads at element ends to grids for BAR and ROD. Only need to do this if there are any offsets.
! Still use PEG to denote element forces (but now at grids, not elem ends)

      IF ((SERIAL_ELEMENT%TYPE == 'BAR     ') .OR. (SERIAL_ELEMENT%TYPE == 'ROD     ')) THEN
         DO I=1,SERIAL_ELEMENT%ELGP
            PROW = 6*(I-1) + 1
            DO J=1,6
               DUM3(PROW+J-1) = SERIAL_ELEMENT%PEG(PROW+J-1)
            ENDDO
            IF (SERIAL_ELEMENT%CAN_ELEM_TYPE_OFFSET == 'Y') THEN
               IF (SERIAL_ELEMENT%OFFSET(I) == 'Y') THEN                     ! Elem is offset at this node so transform PEG (using DUM3)
                  DXI = SERIAL_ELEMENT%OFFDIS(I,1)
                  DYI = SERIAL_ELEMENT%OFFDIS(I,2)
                  DZI = SERIAL_ELEMENT%OFFDIS(I,3)
                  PROW = 6*(I-1) + 1
                  DUM3(PROW)   = SERIAL_ELEMENT%PEG(PROW)
                  DUM3(PROW+1) = SERIAL_ELEMENT%PEG(PROW+1)
                  DUM3(PROW+2) = SERIAL_ELEMENT%PEG(PROW+2)
                  DUM3(PROW+3) = SERIAL_ELEMENT%PEG(PROW+3)                   - DZI*SERIAL_ELEMENT%PEG(PROW+1) + DYI*SERIAL_ELEMENT%PEG(PROW+2)
                  DUM3(PROW+4) = SERIAL_ELEMENT%PEG(PROW+4) + DZI*SERIAL_ELEMENT%PEG(PROW)                     - DXI*SERIAL_ELEMENT%PEG(PROW+2)
                  DUM3(PROW+5) = SERIAL_ELEMENT%PEG(PROW+5) - DYI*SERIAL_ELEMENT%PEG(PROW)   + DXI*SERIAL_ELEMENT%PEG(PROW+1)
               ENDIF
            ENDIF
         ENDDO

         DO I=1,SERIAL_ELEMENT%ELDOF                                      ! PEG is now at grids, not elem ends
            SERIAL_ELEMENT%PEG(I) = DUM3(I)
         ENDDO

      ENDIF



      RETURN

! **********************************************************************************************************************************

! **********************************************************************************************************************************

      END SUBROUTINE TRANSFORM_NODE_FORCES


      SUBROUTINE TRANSFORM_SHELL_STR ( T, STR_VEC, SHR_FAC )

! Transforms a shell stress or strain vector with separate membrane, bending, and transverse shear terms.
! Use SHR_FAC = ONE for stress
! Use SHR_FAC = TWO for engineering strain to make it convert to tensor strain for transforming

      USE PENTIUM_II_KIND, ONLY       :  DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO
      USE FULL_MATRIX_ALGEBRA, ONLY   :  MATMULT_FFF

      IMPLICIT NONE

      REAL(DOUBLE),  INTENT(IN)       :: T(3,3)
      REAL(DOUBLE),  INTENT(INOUT)    :: STR_VEC(9)
      REAL(DOUBLE),  INTENT(IN)       :: SHR_FAC
      REAL(DOUBLE)                    :: STR_TENSOR(3,3)
      REAL(DOUBLE)                    :: DUM33(3,3)


! **********************************************************************************************************************************

                                                           ! Membrane and transverse shear
      STR_TENSOR(1,1) = STR_VEC(1)           ; STR_TENSOR(1,2) = STR_VEC(3) / SHR_FAC ;   STR_TENSOR(1,3) = STR_VEC(7) / SHR_FAC
      STR_TENSOR(2,1) = STR_VEC(3) / SHR_FAC ; STR_TENSOR(2,2) = STR_VEC(2)           ;   STR_TENSOR(2,3) = STR_VEC(8) / SHR_FAC
      STR_TENSOR(3,1) = STR_VEC(7) / SHR_FAC ; STR_TENSOR(3,2) = STR_VEC(8) / SHR_FAC ;   STR_TENSOR(3,3) = ZERO

      CALL MATMULT_FFF (STR_TENSOR, TRANSPOSE(T), 3, 3, 3, DUM33 )
      CALL MATMULT_FFF (T, DUM33, 3, 3, 3, STR_TENSOR )

      STR_VEC(1) = STR_TENSOR(1,1)
      STR_VEC(2) = STR_TENSOR(2,2)
      STR_VEC(3) = STR_TENSOR(1,2) * SHR_FAC
      STR_VEC(7) = STR_TENSOR(1,3) * SHR_FAC
      STR_VEC(8) = STR_TENSOR(2,3) * SHR_FAC

                                                           ! Bending
      STR_TENSOR(1,1) = STR_VEC(4)           ;   STR_TENSOR(1,2) = STR_VEC(6) / SHR_FAC ;   STR_TENSOR(1,3) = ZERO
      STR_TENSOR(2,1) = STR_VEC(6) / SHR_FAC ;   STR_TENSOR(2,2) = STR_VEC(5)           ;   STR_TENSOR(2,3) = ZERO
      STR_TENSOR(3,1) = ZERO                 ;   STR_TENSOR(3,2) = ZERO                 ;   STR_TENSOR(3,3) = ZERO

      CALL MATMULT_FFF (STR_TENSOR, TRANSPOSE(T), 3, 3, 3, DUM33 )
      CALL MATMULT_FFF (T, DUM33, 3, 3, 3, STR_TENSOR )

      STR_VEC(4) = STR_TENSOR(1,1)
      STR_VEC(5) = STR_TENSOR(2,2)
      STR_VEC(6) = STR_TENSOR(1,2) * SHR_FAC


      RETURN


! **********************************************************************************************************************************

      END SUBROUTINE TRANSFORM_SHELL_STR


      RECURSIVE SUBROUTINE STR_TENSOR_TRANSFORM ( CTX, STRESS_TENSOR, STRESS_CORD_SYS )
      USE ELEMENT_WORKSPACE, ONLY : ELEMENT_CONTEXT

! Transforms an input stress or strain tensor in input local elem coord sys to an output coord sys whose actual coord sys ID is
! STRESS_CORD_SYS (0 = basic). For strains, tensor shear strains (engineering shear / 2) must be used.

! The 3x3 transform matrix Tse which transforms a unit vector in elem coords (Ue) to a unit vector in stress output coords (Us) is:

!                                                  Us = Tse*Ue                                                         (1)

! Tse can be written as the product of two transformation matrices Ts0 (transform vector in basic to output s coord sys) and
! the transpose of Te0 (which transforms a vector in basic coords to local elem coords).
! That is:

!                                                 Tse = Ts0*T0e = Ts0*Te0'                                             (2)
!  and its transpose is Tes:
!                                                 Tes = Te0*Ts0' = Te0*T0s                                             (3)


! where Te0 is output in subr ELMGMi as array TE, so Ue = Te0*U0. RCORD(ICORD,4:12) stores T0s = Ts0' row by row, so U0 = T0s*Us.
! Thus eqn (3) is evaluated as Tes = TE*T0S, using RCORD without transposing it. With (2), eqn (1) becomes:

!                                                  Us = (Ts0*Te0')*Ue                                                  (4)

! The 2nd order stress tensor in element local coords is a 3x3 matrix of the 9 (6 independent) stresses:

!                                                       | Sxx  Sxy  Sxz |
!                                                 See = | Syx  Syy  Syz |                                              (5)
!                                                 ~     | Szx  Szy  Szz |

! where Sij = Sji and, for example Sxx is the normal stress in the x direction, Sxy is the shear stress in the xy plane, etc.
! Matrix Tse is used to transform this 2nd order stress tensor from element coords to output coords (Soo) via the equation:

!                                                 Soo = Tse*See*Tse' = Tse*See*Tes                                     (6)
!                                                 ~         ~             ~

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE
      USE CONSTANTS_1, ONLY           :  ZERO, ONE
      USE SCONTR, ONLY                :  BLNK_SUB_NAM, NCORD
      USE IOUNT1, ONLY                :  ERR, F06
      USE TIMDAT, ONLY                :  TSEC
      USE MODEL_STUF, ONLY            :  CORD, RCORD

      USE FULL_MATRIX_ALGEBRA, ONLY   :  MATMULT_FFF

      IMPLICIT NONE
      TYPE(ELEMENT_CONTEXT), INTENT(INOUT) :: CTX

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'STR_TENSOR_TRANSFORM'

      INTEGER(LONG), INTENT(IN)       :: STRESS_CORD_SYS   ! Actual coord system ID for stress/strain/engr force output
      INTEGER(LONG)                   :: I,J               ! DO loop indices
      INTEGER(LONG)                   :: ICORD             ! Internal coord system ID for STRESS_CORD_SYS
      INTEGER(LONG)                   :: K                 ! Counter


      REAL(DOUBLE), INTENT(INOUT)     :: STRESS_TENSOR(3,3)! 3x3 stress or strain tensor: See on input, Soo on output (eqn 6)
      REAL(DOUBLE)                    :: DUM33(3,3)        ! Intermediate array used in calc outputs
      REAL(DOUBLE)                    :: T0S(3,3)          ! Transform matrix from stress output coords to basic
      REAL(DOUBLE)                    :: TES(3,3)          ! Transform matrix from stress output coords to local elem coords
      REAL(DOUBLE)                    :: TSE(3,3)          ! TES': local elem coords to stress output coords



! **********************************************************************************************************************************
! Get transformation matrix T0S from stress coord sys to basic if it exists

      IF (STRESS_CORD_SYS == 0) THEN                       ! STRESS_CORD_SYS was basic so set T0S to the identity matrix

        DO I=1,3
          DO J=1,3
            T0S(I,J) = ZERO
          ENDDO
          T0S(I,I) = ONE
        ENDDO

      ELSE                                                 ! Get T0S for STRESS_CORD_SYS from RCORD

        ICORD = 0
        DO I=1,NCORD                                       ! Get the internal coord system ID for STRESS_CORD_SYS
          IF (STRESS_CORD_SYS == CORD(I,2)) THEN
            ICORD = I
            EXIT
          ENDIF
        ENDDO

        IF (ICORD > 0) THEN                                ! STRESS_CORD_SYS was found so do transformation

          DO I=1,3                                         ! RCORD stores output-to-basic, as in ROT_AXES_MATL_TO_LOC
            DO J=1,3
              K = 3 + 3*(I-1) + J
              T0S(I,J) = RCORD(ICORD,K)
            ENDDO
          ENDDO

        ELSE                                               ! STRESS_CORD_SYS was not found leave tensor in local elem system

          IF (DEFER_ELEMENT_DIAGNOSTIC(CTX)) RETURN
          WRITE(F06,9101) STRESS_CORD_SYS
          RETURN

        ENDIF

      ENDIF

! **********************************************************************************************************************************


      CALL MATMULT_FFF ( CTX%TE , T0S  , 3, 3, 3, TES )        ! Calc TES then transform to get TSE
      DO I=1,3
        DO J=1,3
          TSE(I,J) = TES(J,I)
        ENDDO
      ENDDO
                                                           ! Transform input stress tensor from e coords to o coords
      CALL MATMULT_FFF (STRESS_TENSOR, TES, 3, 3, 3, DUM33 )
      CALL MATMULT_FFF (TSE, DUM33, 3, 3, 3, STRESS_TENSOR )

      RETURN

! **********************************************************************************************************************************
 9101 FORMAT(' *INFORMATION: COORD SYSTEM ',I8,' FOR STRESS TRANSFORMATION IS UNDEFINED. LOCAL ELEMENT COORD SYSTEM WILL BE USED')

! **********************************************************************************************************************************

      END SUBROUTINE STR_TENSOR_TRANSFORM


   END MODULE RESULT_COORDINATES
