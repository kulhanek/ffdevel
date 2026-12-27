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

module ffdev_geoopt_dat

use ffdev_sizes
use ffdev_constants
use ffdev_variables
use smf_xyzfile_type

implicit none

! ------------------------------------------------------------------------------
! minimization methods
integer, parameter     :: MINIMIZATION_STEEPEST_DESCENT    = 0
integer, parameter     :: MINIMIZATION_LBFGS               = 1

character(len=16), parameter :: MINIMIZATION_NAMES(0:1) = &
    [character(len=16) :: 'steepest-descent', 'l-bfgs']

! ------------------------------------------------------------------------------
! how to handle keeping collective variables
integer, parameter     :: RSTMODE_RESTRAINTS    = 0
integer, parameter     :: RSTMODE_CONSTRAINTS   = 1

character(len=16), parameter :: RSTMODE_NAMES(0:1) = &
    [character(len=16) :: 'restraints', 'constraints']

! ------------------------------------------------------------------------------
! how to handle constraints
integer, parameter     :: CONSTRAINTS_AL    = 0
integer, parameter     :: CONSTRAINTS_PC    = 1

character(len=20), parameter :: CONSTRAINTS_NAMES(0:1) = &
    [character(len=20) :: 'augmented-lagrangian', 'projected']

! === [files] ==================================================================
character(len=MAX_PATH) :: OptTopName      ! input topology name
character(len=MAX_PATH) :: OptCrdName      ! input coordinate name
character(len=MAX_PATH) :: OptRstName        = 'final.xyz'  ! final coordinates name
character(len=MAX_PATH) :: OptTrajName       = 'traj.xyz'   ! trajectory name
logical                 :: OptRstInPtsFormat = .false.      ! output result as pts

! === [minimization] ===========================================================
integer         :: OptimizationMethod
integer         :: RstMode = RSTMODE_RESTRAINTS
integer         :: CstMode = CONSTRAINTS_AL    ! used with RSTMODE_CONSTRAINTS

integer         :: NOptSteps                ! max number of steps
integer         :: OutSamples               ! how often write results
integer         :: TrajSamples              ! how often write trajectory
integer         :: DrvSteps                 ! slowly change RST values to target ones

real(DEVDP)     :: MaxRMSG
real(DEVDP)     :: MaxG
real(DEVDP)     :: MinEnergyChange          ! negative number - this test is switched off by default
logical         :: PrintFinalGradient
logical         :: PrintRSTSummary

! === [steepest-descent] =======================================================
real(DEVDP)     :: InitialStepSize
real(DEVDP)     :: MaximalStepSize
real(DEVDP)     :: AcceptRatio
real(DEVDP)     :: RejectRatio
logical         :: AdaptiveStep

! === [L-BFGS] =================================================================
integer         :: NumberOfCorrections

! === [al-constraints] =========================================================
! ALTol stores distance (angstrom) and angular (rad) tolerances.
! ALMu and ALMuMax use kcal/mol/angstrom^2 and kcal/mol/rad^2, respectively, for the two CV groups.
integer         :: ALMaxIter
real(DEVDP)     :: ALTol(2),ALMu(2),ALMuMax(2),ALMuFactor,ALContract,ALRcond

! === [projected-constraints] ==================================================
! ProjTol stores distance (angstrom) and angular (rad) tolerances.
! ProjRestoreMaxStep and ProjMaxStep are in angstroms. ProjSDScale is in angstrom^2 mol/kcal.
integer         :: ProjRestoreMaxIter,ProjRestoreMaxLS,ProjLSMaxIter
real(DEVDP)     :: ProjTol(2),ProjRcond,ProjRestoreTol,ProjRestoreMaxStep,ProjRestoreArmijo
real(DEVDP)     :: ProjMaxStep,ProjCorrRatio,ProjLSShrink,ProjArmijo,ProjSDScale,ProjCurvatureTol

!-------------------------------------------------------------------------------
type(XYZFILE_TYPE)  :: OptTrajFile

!-------------------------------------------------------------------------------
! statistics
integer(8)      :: NumberOfRuns        = 0   ! total number of geometry optimizations
integer(8)      :: NumberOfFailedRuns  = 0   ! total number of failed geometry optimizations
integer(8)      :: NumberOfGrdEvals    = 0   ! total number of gradient evaluations

end module ffdev_geoopt_dat
