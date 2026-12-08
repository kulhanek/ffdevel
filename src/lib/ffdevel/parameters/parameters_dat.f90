! ==============================================================================
! This file is part of FFDevel.
!    Copyright (C) 2013 Petr Kulhanek, kulhanek@chemi.muni.cz
!
! FFDevel is free software: you can redistribute it and/or modify it under
! the terms of the GNU General Public License as published by the Free Software
! Foundation, either version 3 of the License, or (at your option) any later
! version.
!
! FFDevel is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
! FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with FFDevel. If not, see <http://www.gnu.org/licenses/>.
! ==============================================================================

module ffdev_parameters_dat

use ffdev_geometry_dat
use ffdev_constants
use ffdev_variables
use ffdev_topology_dat

! ------------------------------------------------------------------------------

integer,parameter       :: REALM_BOND_R0    = 1
integer,parameter       :: REALM_BOND_K     = 2
integer,parameter       :: REALM_ANGLE_A0   = 3
integer,parameter       :: REALM_ANGLE_K    = 4
integer,parameter       :: REALM_DIH_V      = 5
integer,parameter       :: REALM_DIH_G      = 6
integer,parameter       :: REALM_DIH_SCEE   = 7
integer,parameter       :: REALM_DIH_SCNB   = 8
integer,parameter       :: REALM_IMPR_V     = 9
integer,parameter       :: REALM_IMPR_G     = 10
integer,parameter       :: REALM_DIH_C      = 11
integer,parameter       :: REALM_DIH_O      = 12

! non-bonded - vdW setup - LJ parameters
integer,parameter       :: REALM_VDW_EPS    = 13
integer,parameter       :: REALM_VDW_R0     = 14

! non-bonded - electrostatics
integer,parameter       :: REALM_PAC        = 15

! non-bonded - electrostatics
integer,parameter       :: REALM_GLB_SCEE   = 16
integer,parameter       :: REALM_GLB_SCNB   = 17

integer,parameter       :: REALM_FIRST   = REALM_BOND_R0
integer,parameter       :: REALM_LAST    = REALM_GLB_SCNB

! ------------------------------------------------------------------------------

! parameter description
type PARAMETER_TYPE
    real(DEVDP)         :: value        ! parameter value
    integer             :: realm        ! parameter realm (bond_k,bond_r0,...)
    integer             :: pn           ! dihedral pn
    integer,pointer     :: ids(:)       ! type ids in topologies
    logical             :: enabled      ! parameter is enabled
    integer             :: identity     ! identity index
    integer             :: ti,tj,tk,tl  ! common atom types
    integer             :: pidx         ! helper index to prms() array
end type PARAMETER_TYPE

integer                             :: nparams      ! number of parameters
type(PARAMETER_TYPE),allocatable    :: params(:)    ! parameters

integer                             :: nactparms    ! number of active parameters

! ------------------------------------------------------------------------------

! parameter type
type PARM_TYPE
    character(MAX_TNAME)    :: name
    integer                 :: z
    real(DEVDP)             :: mass
    integer,pointer         :: ids(:)
    ! for amber FF output, LJ parameters
    logical                 :: print_nb
    real(DEVDP)             :: eps
    real(DEVDP)             :: r0
    ! charge statistics
    integer                 :: qcount
    real(DEVDP)             :: minq
    real(DEVDP)             :: maxq
    real(DEVDP)             :: aveq
    real(DEVDP)             :: sdq
end type PARM_TYPE

integer                     :: ntypes    = 0    ! number of types
type(PARM_TYPE),allocatable :: types(:)         ! types

! ------------------------------------------------------------------------------

type GLBNB_TYPE
    integer             :: gti,gtj              ! atom types
    integer             :: setid                ! topology from set
    integer             :: nbt                  ! nb type from topology
! NB parameters
    real(DEVDP)         :: R0NB                 ! r0 for NB
    real(DEVDP)         :: EpsNB                ! r0 for NB
    integer             :: num                  ! number of NB pair occurrences in all topologies
end type GLBNB_TYPE

integer                         :: nnb_types
type(GLBNB_TYPE),allocatable    :: nb_types(:)

! ------------------------------------------------------------------------------

! charges
integer                     :: nprmchrgs = 0    ! number of charges
real(DEVDP),allocatable     :: prmchrgs         ! values

! ------------------------------------------------------------------------------

! NBParamsMode
integer,parameter       :: NB_PARAMS_MODE_LIKE_ONLY     = 1     ! only like nb_types
integer,parameter       :: NB_PARAMS_MODE_ALL           = 2     ! all nb types

! ffdev_parameters_print_parameters modes
integer,parameter       :: PARAMS_SUMMARY_INITIAL       = 1
integer,parameter       :: PARAMS_SUMMARY_OPTIMIZED     = 2
integer,parameter       :: PARAMS_SUMMARY_MODIFIED      = 3
integer,parameter       :: PARAMS_SUMMARY_FULL          = 4

! PAC charge source
integer,parameter       :: PAC_SOURCE_TOPOLOGY          = 1
integer,parameter       :: PAC_SOURCE_GEO               = 2

! === [control] ================================================================
integer         :: NBParamsMode         = NB_PARAMS_MODE_LIKE_ONLY  ! mode for determination of NB parameters
logical         :: PACAsPrms            = .false.                   ! partial atomic charges as parameters
logical         :: OnlyDefinedDihItems  = .true.
logical         :: LockDihC_PN1         = .true.
logical         :: ResetAllSetup        = .true.
integer         :: GlbRngSeed           = 5489                      ! random number generator setup
integer         :: PACSource            = PAC_SOURCE_TOPOLOGY
logical         :: ShowPACStat          = .false.

! === [dih2cos] ===============================================================
integer         :: DIH2COS_MaxN         = 0             ! max length of cos series, 0 = autodetection
integer         :: DIH2COS_NPoints      = 180           ! number of training points
real(DEVDP)     :: DIH2COS_MinV         = 0.01d0        ! min amplitude of each cos item
logical         :: DIH2COS_ReportAll    = .true.        ! report all cos series terms

! === [ranges] =================================================================

! values set in ffdev_params_reset_ranges

real(DEVDP)     :: MinBondD0
real(DEVDP)     :: MaxBondD0
real(DEVDP)     :: MinBondK
real(DEVDP)     :: MaxBondK
real(DEVDP)     :: MinAngleA0
real(DEVDP)     :: MaxAngleA0
real(DEVDP)     :: MinAngleK
real(DEVDP)     :: MaxAngleK
real(DEVDP)     :: MinDihV
real(DEVDP)     :: MaxDihV
real(DEVDP)     :: MinDihG
real(DEVDP)     :: MaxDihG
real(DEVDP)     :: MinDihSCEE
real(DEVDP)     :: MaxDihSCEE
real(DEVDP)     :: MinDihSCNB
real(DEVDP)     :: MaxDihSCNB
real(DEVDP)     :: MinImprV
real(DEVDP)     :: MaxImprV
real(DEVDP)     :: MinImprG
real(DEVDP)     :: MaxImprG
real(DEVDP)     :: MinDihC
real(DEVDP)     :: MaxDihC
real(DEVDP)     :: MinDihO
real(DEVDP)     :: MaxDihO

! non-bonded LJ
real(DEVDP)     :: MinVdwEps
real(DEVDP)     :: MaxVdwEps
real(DEVDP)     :: MinVdwR0
real(DEVDP)     :: MaxVdwR0

! partial atomic charges
real(DEVDP)     :: MinPAC
real(DEVDP)     :: MaxPAC

! torsion 1-4 scaling
real(DEVDP)     :: MinGlbSCEE
real(DEVDP)     :: MaxGlbSCEE
real(DEVDP)     :: MinGlbSCNB
real(DEVDP)     :: MaxGlbSCNB

! === [files] ==================================================================
character(MAX_PATH) :: OutParamFileName         = 'final.prms'      ! output parameters
character(MAX_PATH) :: OutAmberPrmsFileName     = 'final.frcmod'    ! output Amber force field
logical             :: OutAmberPrmsActiveOnly   = .true.

! ------------------------------------------------------------------------------

end module ffdev_parameters_dat
