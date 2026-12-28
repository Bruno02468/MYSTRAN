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

      MODULE ELEMENT_WORKSPACE

      USE PENTIUM_II_KIND, ONLY : BYTE, LONG, DOUBLE
      USE CONSTANTS_1, ONLY : ZERO
      USE MITC_STUF, ONLY : MITC_MAX_NODES => MELGP, MITC_STRESS_POINTS => MSTRPT
      USE SCONTR, ONLY : BLNK_SUB_NAM, MEMATR, MEMATC, MEPROP, MPSOLID, MEFE, MEFEI, MEFER, MEWE, MEWEI, MEWER, MBUG, NSUB, WARN_ERR

      IMPLICIT NONE
      PRIVATE
      PUBLIC :: ELEMENT_CONTEXT, SERIAL_ELEMENT, INIT_ELEMENT_CONTEXT, ELEMENT_WARNING, ELEMENT_WARNING_COUNT, DEFER_ELEMENT_DIAGNOSTIC

      TYPE ELEMENT_CONTEXT
! Private contexts are allocated by INIT_ELEMENT_CONTEXT. A serial-only operation requests
! a retry before consuming matrix results; USERIN and connectivity repair are examples.
         LOGICAL :: PRIVATE_WORKSPACE = .FALSE., REQUIRES_SERIAL = .FALSE.
         CHARACTER(BYTE) :: HAS_OFFSET = 'N'
         INTEGER(LONG) :: WARNING_COUNT = 0
         LOGICAL :: ME_CLEAN = .FALSE., KED_CLEAN = .FALSE.
         CHARACTER(1*BYTE)               :: BUSH_VVEC_OR_CID    = 'N'
         ! Indicator if either one of BUSH_VVEC or BUSH_CID is present
         INTEGER(LONG)                   :: BUSH_CID            = -99
         ! BUSH elem coord system ID (defines elem coord system if not blank on
         !                                                              the CBUSH entry. Val of -99 is default and is used to indicate that
         !                                                              the CID field on CBUSH was blank. BUSH_CID >= 0 indicates the coord
         !                                                              system number of BUSH axes (and x doesn't have to be along grid line)
         INTEGER(LONG)                   :: BUSH_G2 = 0 ! Grid 2 grid number. If 0 then BUSH is grounded there
         INTEGER(LONG)                   :: BUSH_OCID           = -1
         ! BUSH elem offset coord system ID (default -1 is local elem coord sys)
         INTEGER(LONG)                   :: BUSH_VVEC           = 0
         ! If > 0 it is the grid number used to define the BUSB v-vecror
         ! If < 0 is row number in array VVEC where v vector components are found
         ! If = 0 no v-vector was specified
         REAL(DOUBLE)                    :: BUSH_DXA = ZERO ! Offset dist of BUSH elem from end A in elem Xe dir.
         REAL(DOUBLE)                    :: BUSH_DXB = ZERO ! Offset dist of BUSH elem from end B in elem Xe dir.=L - DXA
         REAL(DOUBLE)                    :: BUSH_DY = ZERO ! Offset distance of BUSH elem from  in elem Ye direction
         REAL(DOUBLE)                    :: BUSH_DZ = ZERO ! Offset distance of BUSH elem from  in elem Ze direction
         CHARACTER(1*BYTE)               :: CAN_ELEM_TYPE_OFFSET= 'N'
         ! Indicates if element type can be offset
         CHARACTER(LEN(BLNK_SUB_NAM))    :: ERR_SUB_NAM(MEFE)   = ' '
         ! Subrs where errors occur. Used for debug Space GASS err array outputs
         CHARACTER(4*BYTE)               :: FAILURE_THEORY      = 'NONE'
         ! Indicates type of failure theory
         CHARACTER(8*BYTE)               :: PCOMP_PROPS         = 'N'
         ! If 'Y' then element uses PCOMP properties
         CHARACTER(3*BYTE)               :: PCOMP_LAM           = '   '
         ! If 'SYM' then PCOMP is a symmetric layup, otherwise it is nonsym
         CHARACTER(1*BYTE)               :: SHELL_MB_COUPLING   = 'N'
         ! 'Y' if the shell has membrane-bending coupling (SHELL_B /= 0):
         ! a nonsymmetric PCOMP layup or a PSHELL with MID4. Set in subr
         ! SHELL_ABD_MATRICES.
         CHARACTER(1*BYTE)               :: SHELL_T_MOD         = 'N'
         ! Reset to 'Y' if SHELL_T is modified (as for example when
         ! INTL_MID(3) = 0 or G1Z, G2Z transverse shear modulii = 0 (in order
         ! to get subrs QPLT2,3 and TPLT2 to work when transv shear flex = 0
         CHARACTER(8*BYTE)               :: TE_IDENT            = 'N'
         ! If 'Y' then TE element transformation matrix is an identity matrix
         CHARACTER(8*BYTE)               :: TYPE                = '        '
         ! The type of the specific elem being processed (value from ELMTYP)
         INTEGER(LONG)                   :: EID                 = 0
         ! Current elem ID (actual, not internal)
         INTEGER(LONG)                   :: ELAS_COMP(2) = 0 ! Displ comp nos (1 thru 6), at each elem G.P. for a CELAS elem
         INTEGER(LONG)                   :: ELDOF               = 0
         ! The specific number of DOF's for the current elem
         INTEGER(LONG)                   :: ELGP                = 0
         ! The number of grid points that the the current elem connects to
         INTEGER(LONG)                   :: ELNO                = 0
         ! The internal elem ID ( 1 to NELE) of the current element
         INTEGER(LONG)                   :: EMG_IFE(MEFE,MEFEI) = 0
         ! Array of integer data for EMG errors
         INTEGER(LONG)                   :: EMG_IWE(MEWE,MEWEI) = 0
         ! Array of integer data for EMG warnings
         INTEGER(LONG)                   :: NUM_EMG_FATAL_ERRS  = 0
         ! The number of errors found in one execution of subr EMG
         INTEGER(LONG)                   :: INTL_MID(MEMATC) = 0
         ! Internal material ID's for the current elem
         INTEGER(LONG)                   :: INTL_PID            = 0
         ! Internal property ID for the current elem
         INTEGER(LONG)                   :: ISOLID(MPSOLID)     = (/0, 0, -1, 0, 0, 0/)
         ! Data from PSOLID B.D. entry on integration for solid elements
         !                                                              ISOLID(1) = PSOLID ID
         !                                                              ISOLID(2) = Matl ID
         !                                                              ISOLID(3) = Matl coord system ID
         !                                                              ISOLID(4) = Integration order
         !                                                              ISOLID(5) = Stress locations
         !                                                              ISOLID(6) = Integration scheme
         INTEGER(LONG)                   :: MTRL_TYPE(MEMATC) = 0
         ! Material types for this element (1 for MAT1, 8 for MAT8, etc). There
         ! can be diff types for membrane, bending, shear and mem/bend coupling
         ! Currently the 1st 4 col's are for:
         ! 1) membrane, 2) bending, 3) trans shear, 4) membrane/bending coupling
         INTEGER(LONG)                   :: NUM_PLIES           = 1
         ! Number of plies in a shell using PCOMP
         INTEGER(LONG)                   :: PLY_NUM             = 1
         ! The ply number in a composite layup defined by a PCOMP
         REAL(DOUBLE)                    :: ALPVEC(6,MEMATC) = ZERO
         ! Vector of CTE's. x,y,z,xy,yz,zx in material coordinates initially
         ! then transformed to element coordinates for most element types.
         ! For shells, column i is for material MIDi. i=1..4.
         ! For solids, only the column 1 is used.
         ! They are engineering strain per unit temperature change
         ! rather than tensor components so the shear components
         ! must be divided by 2 before transforming and used as-is
         ! for multiplying by elasticity.
         REAL(DOUBLE)                    :: BENSUM              = ZERO
         ! Sum of diag stiffness from KB for rotation DOF's
         REAL(DOUBLE)                    :: BMEANT(8,12) = ZERO
         ! Transpose of strain-displ matrix for the quad memb with warp (HBAR)
         REAL(DOUBLE)                    :: EB(3,3) = ZERO
         ! Plane stress material matrix for bending
         REAL(DOUBLE)                    :: EM(3,3) = ZERO
         ! Plane stress material matrix for in-plane stress
         REAL(DOUBLE)                    :: EBM(3,3) = ZERO
         ! Bending/membrane coupling material matrix
         REAL(DOUBLE)                    :: ES(6,6) = ZERO
         ! 3D stress material matrix
         REAL(DOUBLE)                    :: ET(2,2) = ZERO
         ! 2D transverse shear material matrix
         REAL(DOUBLE)                    :: ELEM_LEN_AB         = ZERO
         ! Length of elem between elem ends A and B including effects of offsets
         REAL(DOUBLE)                    :: ELEM_LEN_12         = ZERO
         ! Length of elem between grids 1 and 2 including effects of offsets
         REAL(DOUBLE)                    :: EMG_RFE(MEFE,MEFER) = ZERO
         ! Array of real data for EMG errors
         REAL(DOUBLE)                    :: EMG_RWE(MEWE,MEWER) = ZERO
         ! Array of real data for EMG warnings
         REAL(DOUBLE)                    :: EMAT(MEMATR,MEMATC) = ZERO
         ! Array of matl props for the elem
         REAL(DOUBLE)                    :: EPROP(MEPROP) = ZERO
         ! Array of elem properties (area, area MOI;s, etc) for the elem
         REAL(DOUBLE)                    :: FCONV(3) = ZERO
         ! Array of constants to convert stresses to engr forces for elem
         ! Except CELAS where it converts force to stress
         REAL(DOUBLE)                    :: HBAR                = ZERO
         ! For the quad elem, the dist from the mean plane to the G.P.'s
         REAL(DOUBLE)                    :: HEXA_DELTA          = ZERO
         ! Angle to rotate TE to go from local x axis being parallel to side 1-2
         !                                                              to local x axis splitting the angle between the 2 diagonals
         REAL(DOUBLE)                    :: HEXA_GAMMA          = ZERO
         ! Angle between side 1-2 and diag from G.P 2 to G.P.4 of a HEXA element
         REAL(DOUBLE)                    :: HEXA_THETA          = ZERO
         ! Angle between side 1-2 and diag from G.P 1 to G.P.3 of a HEXA element
         REAL(DOUBLE)                    :: MASS_PER_UNIT_AREA  = ZERO
         ! Shell element mass/area (incl NSM and mat'l density times thickness)
         REAL(DOUBLE)                    :: MXWARP              = ZERO
         ! Current quad elem maximum warp before warning message written
         !                                                              A finite value for this is calcd in sub ELMGM2 based on the elem size
         REAL(DOUBLE)                    :: PHI_SQ              = ZERO
         ! Finite elem shear correction factor
         REAL(DOUBLE)                    :: PSI_HAT             = ZERO
         ! BENSUM/SHRSUM (Note: this goes to 0 as KS goes to infinity)
         REAL(DOUBLE)                    :: QUAD_DELTA          = ZERO
         ! Angle to rotate TE to go from local x axis being parallel to side 1-2
         !                                                              to local x axis splitting the angle between the 2 diagonals
         REAL(DOUBLE)                    :: QUAD_GAMMA          = ZERO
         ! Angle between side 1-2 and diag from G.P 2 to G.P.4 of a QUAD element
         REAL(DOUBLE)                    :: QUAD_THETA          = ZERO
         ! Angle between side 1-2 and diag from G.P 1 to G.P.3 of a QUAD element
         REAL(DOUBLE)                    :: RHO(MEMATC) = ZERO
         ! Vector of material densities
         REAL(DOUBLE)                    :: SHELL_A(3,3) = ZERO
         ! Membrane force resultant/strain matrix for shell elems
         REAL(DOUBLE)                    :: SHELL_B(3,3) = ZERO
         ! Membrane/bend coupling force resultant/strain matrix for shell elems
         REAL(DOUBLE)                    :: SHELL_D(3,3) = ZERO
         ! Bending force resultant/strain matrix for shell elems
         REAL(DOUBLE)                    :: SHELL_ALP(6,MEMATC) = ZERO
         ! Effective CTE matrix for shell elems (used for MAT2 output on PCOMP)
         REAL(DOUBLE)                    :: SHELL_AALP(3) = ZERO
         ! Membrane matl matrix times CTE matrix for shell elems
         REAL(DOUBLE)                    :: SHELL_BALP(3) = ZERO
         ! Mem/bend coupling matl matrix times CTE matrix for shell elems
         REAL(DOUBLE)                    :: SHELL_DALP(3) = ZERO
         ! Bending matl matrix times CTE matrix for shell elems
         REAL(DOUBLE)                    :: SHELL_TALP(2) = ZERO
         ! Transverse shear matl matrix times CTE matrix for shell elems
         REAL(DOUBLE)                    :: SHELL_T(2,2) = ZERO
         ! Transverse shear force resultant/strain matrix for shell elems
         REAL(DOUBLE)                    :: SHELL_PROP_ALP(3) = ZERO
         ! matrix resulting from material matrix times coeff of thermal
         !                                                              expansion vector times a property (thickness or bending MOI)
         REAL(DOUBLE)                    :: SHELL_STR_ANGLE(5) = ZERO
         ! Angle of element coordinate system from cartesial local coordinate system
         ! at each stress output point
         REAL(DOUBLE)                    :: SHRSUM              = ZERO
         ! Sum of diag stiffness from KS for rotation DOF's
         REAL(DOUBLE)                    :: ULT_STRE(9,MEMATC) = ZERO
         ! Array of material stress allowables for the elem
         ! tens/compr dir 1, tens/compr dir 2, tens/compr dir 3, shear 12,23,31
         REAL(DOUBLE)                    :: ULT_STRN(9,MEMATC) = ZERO
         ! Array of material strain allowables for the elem
         REAL(DOUBLE)                    :: STRAIN(9) = ZERO
         ! Array of elem strains for one S/C
         REAL(DOUBLE)                    :: STRESS(9) = ZERO
         ! Array of elem stresses for one S/C
         ! Except CELAS where it is force, not stress.
         REAL(DOUBLE)                    :: TE(3,3) = ZERO
         ! Coord system transformation matrix (3 x 3) such that UEL = TE*UEB
         REAL(DOUBLE)                    :: TE_GA_GB(3,3) = ZERO
         ! Coord system transformation matrix (3 x 3) for BUSH
         REAL(DOUBLE)                    :: T1P(6,6) = ZERO
         ! Coord transf matrix for 6x6 ply material matrices (6 stresses)
         REAL(DOUBLE)                    :: T1M(3,3) = ZERO
         ! Portion of T1P for shell membrane and bending stresses
         REAL(DOUBLE)                    :: T1T(2,2) = ZERO
         ! Portion of T1P for shell transverse shear stresses
         REAL(DOUBLE)                    :: T2P(6,6) = ZERO
         ! Inverse of T1P
         REAL(DOUBLE)                    :: T2M(3,3) = ZERO
         ! Portion of T2P for shell membrane and bending stresses
         REAL(DOUBLE)                    :: T2T(2,2) = ZERO
         ! Portion of T2P for shell transverse shear stresses
         REAL(DOUBLE)                    :: THETAM              = ZERO
         ! Material orientation angle relative to side 1-2 of element
         REAL(DOUBLE)                    :: THETA_PLY           = ZERO
         ! Angle of ply longitudinal axis relative to THETAM
         REAL(DOUBLE)                    :: TPLY                = ZERO
         ! Ply thickness
         REAL(DOUBLE)                    :: TREF(MEMATC) = ZERO
         ! Vector of ref temps (membrane, bending, transverse shear)
         REAL(DOUBLE)                    :: WARP_WARN           = ZERO
         ! Amount of quad warp before a warning msg is written. It is calculated
         !                                                              in subr ELMGM2 as EPS4 times the average diagonal length
         REAL(DOUBLE)                    :: XTB(3,3) = ZERO
         ! Basic elem coords of the 3 grids of 1 of the 4 TPLT2 tria elems that
         !                                                              form a MIN4T QUAD4
         REAL(DOUBLE)                    :: XTL(3,3) = ZERO
         ! Local elem coords of the 3 grids of 1 of the 4 TPLT2 tria elems that
         !                                                              form a MIN4T QUAD4
         REAL(DOUBLE)                    :: ZPLY                = ZERO
         ! Coord of mid plane of a ply rel to mid plane of element
         REAL(DOUBLE)                    :: ZS(9) = ZERO
         ! Array of stress recovery coefficients for the current elem
         REAL(DOUBLE)                    :: ZOFFS               = ZERO
         ! Plate offset
         CHARACTER(1*BYTE), ALLOCATABLE  :: OFFSET(:) ! 'Y' or 'N' to indicate whether elem has offsets at any of it's G.P.'s
         INTEGER(LONG), ALLOCATABLE      :: AGRID(:) ! Actual grid points for the current elem
         INTEGER(LONG), ALLOCATABLE      :: BGRID(:) ! Row numbers in array GRID_ID where current elems actual grids exist
         INTEGER(LONG), ALLOCATABLE      :: DOFPIN(:) ! Integers 1-6 (or 0) to indicate displ comps pinned at each elem grid
         REAL(DOUBLE) , ALLOCATABLE      :: BE1(:,:,:) ! Array of elem membrane strain per unit displ for the elem
         REAL(DOUBLE) , ALLOCATABLE      :: BE2(:,:,:) ! Array of elem bending strain per unit displ for the elem
         REAL(DOUBLE) , ALLOCATABLE      :: BE3(:,:,:) ! Array of elem transv shear strain per unit displ for elem
         REAL(DOUBLE) , ALLOCATABLE      :: DT(:,:) ! Temp and temp grad data for the current elem for all subcases
         REAL(DOUBLE) , ALLOCATABLE      :: KE(:,:) ! Current elem stiffness matrix
         REAL(DOUBLE)                    :: KEO_BUSH(12,12) = ZERO ! BUSH elem stiffness matrix in local elem coords with offsets
         REAL(DOUBLE) , ALLOCATABLE      :: KED(:,:) ! Current elem linear differential stiffness matrix
         REAL(DOUBLE) , ALLOCATABLE      :: KEG(:,:) ! Current elem stiffness matrix in global coords with offsets
         REAL(DOUBLE) , ALLOCATABLE      :: KEM(:,:) ! Current elem material stiffness matrix
         REAL(DOUBLE) , ALLOCATABLE      :: ME(:,:) ! Current elem mass matrix
         REAL(DOUBLE) , ALLOCATABLE      :: OFFDIS(:,:) ! Elem offset distances used in offset calcs in subr ELMOFF
         !                                                              Set equal to OFFDIS_G in subr ELMGM1 since offsets are processed
         !                                                              in global coords. So, any reference to OFFDIS after ELMGM1 will
         !                                                              mean offsets in global coords.
         REAL(DOUBLE)                    :: OFFDIS_L(2,3) = ZERO ! Elem offsets for BUSH in local, CID, coord system
         REAL(DOUBLE) , ALLOCATABLE      :: OFFDIS_O(:,:) ! Elem offsets based on input values (saved for posterity)
         REAL(DOUBLE) , ALLOCATABLE      :: OFFDIS_B(:,:) ! Elem offsets in basic coord system
         REAL(DOUBLE) , ALLOCATABLE      :: OFFDIS_G(:,:) ! Elem offsets in global coord system
         REAL(DOUBLE)                    :: OFFDIS_GA_GB(2,3) = ZERO ! Elem offsets for BUSH in coord sys along & normal to BUSH axis
         REAL(DOUBLE) , ALLOCATABLE      :: PEB(:) ! Array of current elem nodal forces in basic coords for one S/C
         REAL(DOUBLE) , ALLOCATABLE      :: PEG(:) ! Array of current elem nodal forces in global coords for one S/C
         REAL(DOUBLE)                    :: PE_GA_GB(12) = ZERO ! BUSH element nodal loads in coord sys with x along the line GA-GB
         REAL(DOUBLE) , ALLOCATABLE      :: PEL(:) ! Array of current elem nodal forces in local elem coords for one S/C
         !                                                              PEL is always calculated, and stays in, the local element coord system
         !                                                              If PARAM ELFORCEN is BASIC or GLOBAL then PEB or PEG is used
         !                                                              for output to the E L E M  N O D A L   F O R C E S
         REAL(DOUBLE) , ALLOCATABLE      :: PRESS(:,:) ! Elem pressure data for the current elem for all subcases
         REAL(DOUBLE) , ALLOCATABLE      :: PTE(:,:) ! Elem thermal loads for the current elem for all subcases
         REAL(DOUBLE) , ALLOCATABLE      :: PPE(:,:) ! Elem pressure loads for the current elem for all subcases
         REAL(DOUBLE) , ALLOCATABLE      :: SE1(:,:,:) ! Array of elem membrane stress per unit displ for the elem
         REAL(DOUBLE) , ALLOCATABLE      :: SE2(:,:,:) ! Array of elem bending stress per unit displ for the elem
         REAL(DOUBLE) , ALLOCATABLE      :: SE3(:,:,:) ! Array of elem transv shear strain per unit displ for elem
         REAL(DOUBLE) , ALLOCATABLE      :: STE1(:,:,:) ! Elem thermal stress corrections for membrane stress
         !                                                              (3D solids: internal-mode thermal normal strains)
         REAL(DOUBLE) , ALLOCATABLE      :: STE2(:,:,:) ! Elem thermal stress corrections for bending stress
         !                                                              (3D solids: internal-mode thermal shear strains)
         REAL(DOUBLE) , ALLOCATABLE      :: STE3(:,:,:) ! Elem thermal stress corrections for transv shear stress
         !                                                              (3D solids: row 1 = temperature - TREF at the point)
         REAL(DOUBLE) , ALLOCATABLE      :: UGG(:) ! Array of displs at grids of one elem in global coords for one S/C
         ! UGG is a partition of the G-set global displs solved for in MYSTRAN
         ! for one elements grids
         REAL(DOUBLE) , ALLOCATABLE      :: UEG(:) ! Array of displs at nodes* of one elem in global coords for one S/C
         REAL(DOUBLE) , ALLOCATABLE      :: UEB(:) ! Array of displs at nodes* of one elem in basic coords for one S/C
         REAL(DOUBLE) , ALLOCATABLE      :: UEL(:) ! Array of displs at nodes* of one elem in local elem coords for 1 S/C
         REAL(DOUBLE) , ALLOCATABLE      :: XEB(:,:) ! Array of basic coordinates of the grids of the elem + V vector
         REAL(DOUBLE) , ALLOCATABLE      :: XEL(:,:) ! Array of local elem coordinates of the grids of the elem
         REAL(DOUBLE) , ALLOCATABLE      :: XGL(:,:) ! Array of local elem coordinates of the Gauss points of the elem
         CHARACTER( 8*BYTE)              :: USERIN_LOAD_MAT_NAME = ' ' ! Load  matrix name from USERIN_MAT_NAMES
         CHARACTER( 8*BYTE)              :: USERIN_MASS_MAT_NAME = ' ' ! Mass  matrix name from USERIN_MAT_NAMES
         CHARACTER( 8*BYTE)              :: USERIN_RBM0_MAT_NAME = ' ' ! RBM0  matrix name from USERIN_MAT_NAMES
         CHARACTER( 8*BYTE)              :: USERIN_STIF_MAT_NAME = ' ' ! Stiff matrix name from USERIN_MAT_NAMES
         INTEGER(LONG), ALLOCATABLE      :: USERIN_ACT_GRIDS(:) ! Array of actual grids (not incl SPOINT's) for a USERIN elem
         INTEGER(LONG), ALLOCATABLE      :: USERIN_ACT_COMPS(:) ! Array of integers 1-6 of grid components for USERIN_ACT_GRIDS. Each
         !                                                              row has a list of all comps for that grid, e.g. 125 for comps 1,2,5
         INTEGER(LONG)                   :: USERIN_CID0 = 0 ! ID that defines basic coord sys of USERIN elem rel to model basic sys
         INTEGER(LONG)                   :: USERIN_IN4_INDEX  = 0
         ! Index number (1 to NUM_IN4_files) of an IN4fil
         INTEGER(LONG)                   :: USERIN_NUM_BDY_DOF  = 0
         ! Number of physical boundary DOF's for a USERIN elem
         INTEGER(LONG)                   :: USERIN_NUM_ACT_GRDS = 0
         ! Number of actual grids for a USERIN elem (not counting SPOINT's)
         INTEGER(LONG)                   :: USERIN_NUM_SPOINTS  = 0
! MITC data computed at the element nodes and shared by the shell kernels.
         REAL(DOUBLE)                    :: DIRECTOR(3,MITC_MAX_NODES) = ZERO
         REAL(DOUBLE)                    :: DIR_THICKNESS(MITC_MAX_NODES) = ZERO
         REAL(DOUBLE)                    :: GP_RS(2,MITC_MAX_NODES) = ZERO
         REAL(DOUBLE)                    :: BUB_V1(3) = ZERO
         REAL(DOUBLE)                    :: BUB_V2(3) = ZERO
! Free thermal curvature and surface strain corrections per unit temperature;
! stress recovery subtracts these strains to report only mechanical stress.
         REAL(DOUBLE)                    :: THERM_KAPPA(3,MITC_STRESS_POINTS) = ZERO
         REAL(DOUBLE)                    :: THERM_EPSM(3,MITC_STRESS_POINTS) = ZERO
         REAL(DOUBLE)                    :: THERM_GAM(2,MITC_STRESS_POINTS) = ZERO
         REAL(DOUBLE)                    :: THERM_EPSM_B(3,MITC_STRESS_POINTS) = ZERO
         REAL(DOUBLE)                    :: THERM_EPSM_4(3,MITC_STRESS_POINTS) = ZERO
         REAL(DOUBLE)                    :: THERM_KAPPA_4(3,MITC_STRESS_POINTS) = ZERO
! CQUAD8 material direction in local element coordinates (projected on each tangent plane).
         LOGICAL                         :: Q8_MCID_USED = .FALSE.
         INTEGER(LONG)                   :: Q8_MCID_CID = 0
         REAL(DOUBLE)                    :: Q8_MCID_X(3) = ZERO
         INTEGER(LONG)                   :: WRT_BUG(0:MBUG-1) = 0
         ! WRT_BUG specifies what to write to the BUG file. Set by C.C. ELDATA
         REAL(DOUBLE) :: USERIN_RBM0(6,6) = ZERO  ! Rigid-body mass of a USERIN element
      END TYPE ELEMENT_CONTEXT

! Legacy LINK workflow owns this workspace; element kernels use only their explicit context.
      TYPE(ELEMENT_CONTEXT), SAVE :: SERIAL_ELEMENT

      CONTAINS

! Allocate a fresh, independent context after the serial single-element arrays have been allocated.
! No element values are copied. MATRIX_ONLY avoids LSUB-sized load workspaces in eigenvalue runs.
! On allocation failure, IERR is nonzero; allocatable components are released with the context.
      RECURSIVE SUBROUTINE INIT_ELEMENT_CONTEXT ( CTX, MATRIX_ONLY, IERR )
      TYPE(ELEMENT_CONTEXT), INTENT(OUT) :: CTX
      LOGICAL, INTENT(IN) :: MATRIX_ONLY
      INTEGER(LONG), INTENT(OUT) :: IERR
      INTEGER(LONG) :: NCOL

      CTX%PRIVATE_WORKSPACE = .TRUE.
      IERR = 0

      IF (ALLOCATED(SERIAL_ELEMENT%OFFSET)) THEN
         ALLOCATE(CTX%OFFSET(SIZE(SERIAL_ELEMENT%OFFSET,1)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%OFFSET = ' '
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%AGRID)) THEN
         ALLOCATE(CTX%AGRID(SIZE(SERIAL_ELEMENT%AGRID,1)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%AGRID = 0
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%BGRID)) THEN
         ALLOCATE(CTX%BGRID(SIZE(SERIAL_ELEMENT%BGRID,1)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%BGRID = 0
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%DOFPIN)) THEN
         ALLOCATE(CTX%DOFPIN(SIZE(SERIAL_ELEMENT%DOFPIN,1)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%DOFPIN = 0
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%BE1)) THEN
         ALLOCATE(CTX%BE1(SIZE(SERIAL_ELEMENT%BE1,1), SIZE(SERIAL_ELEMENT%BE1,2), SIZE(SERIAL_ELEMENT%BE1,3)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%BE1 = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%BE2)) THEN
         ALLOCATE(CTX%BE2(SIZE(SERIAL_ELEMENT%BE2,1), SIZE(SERIAL_ELEMENT%BE2,2), SIZE(SERIAL_ELEMENT%BE2,3)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%BE2 = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%BE3)) THEN
         ALLOCATE(CTX%BE3(SIZE(SERIAL_ELEMENT%BE3,1), SIZE(SERIAL_ELEMENT%BE3,2), SIZE(SERIAL_ELEMENT%BE3,3)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%BE3 = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%DT)) THEN
         NCOL = SIZE(SERIAL_ELEMENT%DT,2)
         IF (MATRIX_ONLY) NCOL = MIN(NCOL, MAX(NSUB,1_LONG))
         ALLOCATE(CTX%DT(SIZE(SERIAL_ELEMENT%DT,1), NCOL), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%DT = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%KE)) THEN
         ALLOCATE(CTX%KE(SIZE(SERIAL_ELEMENT%KE,1), SIZE(SERIAL_ELEMENT%KE,2)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%KE = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%KED)) THEN
         ALLOCATE(CTX%KED(SIZE(SERIAL_ELEMENT%KED,1), SIZE(SERIAL_ELEMENT%KED,2)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%KED = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%KEG)) THEN
         ALLOCATE(CTX%KEG(SIZE(SERIAL_ELEMENT%KEG,1), SIZE(SERIAL_ELEMENT%KEG,2)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%KEG = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%KEM)) THEN
         ALLOCATE(CTX%KEM(SIZE(SERIAL_ELEMENT%KEM,1), SIZE(SERIAL_ELEMENT%KEM,2)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%KEM = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%ME)) THEN
         ALLOCATE(CTX%ME(SIZE(SERIAL_ELEMENT%ME,1), SIZE(SERIAL_ELEMENT%ME,2)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%ME = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%OFFDIS)) THEN
         ALLOCATE(CTX%OFFDIS(SIZE(SERIAL_ELEMENT%OFFDIS,1), SIZE(SERIAL_ELEMENT%OFFDIS,2)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%OFFDIS = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%OFFDIS_O)) THEN
         ALLOCATE(CTX%OFFDIS_O(SIZE(SERIAL_ELEMENT%OFFDIS_O,1), SIZE(SERIAL_ELEMENT%OFFDIS_O,2)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%OFFDIS_O = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%OFFDIS_B)) THEN
         ALLOCATE(CTX%OFFDIS_B(SIZE(SERIAL_ELEMENT%OFFDIS_B,1), SIZE(SERIAL_ELEMENT%OFFDIS_B,2)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%OFFDIS_B = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%OFFDIS_G)) THEN
         ALLOCATE(CTX%OFFDIS_G(SIZE(SERIAL_ELEMENT%OFFDIS_G,1), SIZE(SERIAL_ELEMENT%OFFDIS_G,2)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%OFFDIS_G = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%PEB)) THEN
         ALLOCATE(CTX%PEB(SIZE(SERIAL_ELEMENT%PEB,1)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%PEB = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%PEG)) THEN
         ALLOCATE(CTX%PEG(SIZE(SERIAL_ELEMENT%PEG,1)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%PEG = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%PEL)) THEN
         ALLOCATE(CTX%PEL(SIZE(SERIAL_ELEMENT%PEL,1)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%PEL = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%PRESS)) THEN
         NCOL = SIZE(SERIAL_ELEMENT%PRESS,2)
         IF (MATRIX_ONLY) NCOL = MIN(NCOL, MAX(NSUB,1_LONG))
         ALLOCATE(CTX%PRESS(SIZE(SERIAL_ELEMENT%PRESS,1), NCOL), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%PRESS = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%PTE)) THEN
         NCOL = SIZE(SERIAL_ELEMENT%PTE,2)
         IF (MATRIX_ONLY) NCOL = MIN(NCOL, MAX(NSUB,1_LONG))
         ALLOCATE(CTX%PTE(SIZE(SERIAL_ELEMENT%PTE,1), NCOL), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%PTE = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%PPE)) THEN
         NCOL = SIZE(SERIAL_ELEMENT%PPE,2)
         IF (MATRIX_ONLY) NCOL = MIN(NCOL, MAX(NSUB,1_LONG))
         ALLOCATE(CTX%PPE(SIZE(SERIAL_ELEMENT%PPE,1), NCOL), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%PPE = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%SE1)) THEN
         ALLOCATE(CTX%SE1(SIZE(SERIAL_ELEMENT%SE1,1), SIZE(SERIAL_ELEMENT%SE1,2), SIZE(SERIAL_ELEMENT%SE1,3)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%SE1 = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%SE2)) THEN
         ALLOCATE(CTX%SE2(SIZE(SERIAL_ELEMENT%SE2,1), SIZE(SERIAL_ELEMENT%SE2,2), SIZE(SERIAL_ELEMENT%SE2,3)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%SE2 = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%SE3)) THEN
         ALLOCATE(CTX%SE3(SIZE(SERIAL_ELEMENT%SE3,1), SIZE(SERIAL_ELEMENT%SE3,2), SIZE(SERIAL_ELEMENT%SE3,3)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%SE3 = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%STE1)) THEN
         NCOL = SIZE(SERIAL_ELEMENT%STE1,2)
         IF (MATRIX_ONLY) NCOL = MIN(NCOL, MAX(NSUB,1_LONG))
         ALLOCATE(CTX%STE1(SIZE(SERIAL_ELEMENT%STE1,1), NCOL, SIZE(SERIAL_ELEMENT%STE1,3)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%STE1 = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%STE2)) THEN
         NCOL = SIZE(SERIAL_ELEMENT%STE2,2)
         IF (MATRIX_ONLY) NCOL = MIN(NCOL, MAX(NSUB,1_LONG))
         ALLOCATE(CTX%STE2(SIZE(SERIAL_ELEMENT%STE2,1), NCOL, SIZE(SERIAL_ELEMENT%STE2,3)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%STE2 = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%STE3)) THEN
         NCOL = SIZE(SERIAL_ELEMENT%STE3,2)
         IF (MATRIX_ONLY) NCOL = MIN(NCOL, MAX(NSUB,1_LONG))
         ALLOCATE(CTX%STE3(SIZE(SERIAL_ELEMENT%STE3,1), NCOL, SIZE(SERIAL_ELEMENT%STE3,3)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%STE3 = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%UGG)) THEN
         ALLOCATE(CTX%UGG(SIZE(SERIAL_ELEMENT%UGG,1)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%UGG = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%UEG)) THEN
         ALLOCATE(CTX%UEG(SIZE(SERIAL_ELEMENT%UEG,1)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%UEG = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%UEB)) THEN
         ALLOCATE(CTX%UEB(SIZE(SERIAL_ELEMENT%UEB,1)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%UEB = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%UEL)) THEN
         ALLOCATE(CTX%UEL(SIZE(SERIAL_ELEMENT%UEL,1)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%UEL = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%XEB)) THEN
         ALLOCATE(CTX%XEB(SIZE(SERIAL_ELEMENT%XEB,1), SIZE(SERIAL_ELEMENT%XEB,2)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%XEB = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%XEL)) THEN
         ALLOCATE(CTX%XEL(SIZE(SERIAL_ELEMENT%XEL,1), SIZE(SERIAL_ELEMENT%XEL,2)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%XEL = ZERO
      ENDIF
      IF (ALLOCATED(SERIAL_ELEMENT%XGL)) THEN
         ALLOCATE(CTX%XGL(SIZE(SERIAL_ELEMENT%XGL,1), SIZE(SERIAL_ELEMENT%XGL,2)), STAT=IERR)
         IF (IERR /= 0) RETURN
         CTX%XGL = ZERO
      ENDIF
      END SUBROUTINE INIT_ELEMENT_CONTEXT

! A worker must not emit diagnostic output or change global error counts. The caller
! unwinds to the assembly driver, which replays this element serially.
      RECURSIVE LOGICAL FUNCTION DEFER_ELEMENT_DIAGNOSTIC ( CTX )
      TYPE(ELEMENT_CONTEXT), INTENT(INOUT) :: CTX
      DEFER_ELEMENT_DIAGNOSTIC = CTX%PRIVATE_WORKSPACE
      IF (DEFER_ELEMENT_DIAGNOSTIC) CTX%REQUIRES_SERIAL = .TRUE.
      END FUNCTION DEFER_ELEMENT_DIAGNOSTIC

      RECURSIVE SUBROUTINE ELEMENT_WARNING ( CTX )
      TYPE(ELEMENT_CONTEXT), INTENT(INOUT) :: CTX
      IF (CTX%PRIVATE_WORKSPACE) THEN
         CTX%WARNING_COUNT = CTX%WARNING_COUNT + 1
      ELSE
         WARN_ERR = WARN_ERR + 1
      ENDIF
      END SUBROUTINE ELEMENT_WARNING

      RECURSIVE FUNCTION ELEMENT_WARNING_COUNT ( CTX ) RESULT(NWARN)
      TYPE(ELEMENT_CONTEXT), INTENT(IN) :: CTX
      INTEGER(LONG) :: NWARN
      IF (CTX%PRIVATE_WORKSPACE) THEN
         NWARN = CTX%WARNING_COUNT
      ELSE
         NWARN = WARN_ERR
      ENDIF
      END FUNCTION ELEMENT_WARNING_COUNT

      END MODULE ELEMENT_WORKSPACE
