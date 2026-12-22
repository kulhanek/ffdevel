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

! === [files] ==================================================================
character(len=MAX_PATH) :: OptTopName      ! input topology name
character(len=MAX_PATH) :: OptCrdName      ! input coordinate name
character(len=MAX_PATH) :: OptRstName        = 'final.xyz'  ! final coordinates name
character(len=MAX_PATH) :: OptTrajName       = 'traj.xyz'   ! trajectory name
logical                 :: OptRstInPtsFormat = .false.      ! output result as pts

! === [minimization] ===========================================================
! Augmented Lagrangian controls ordered by distance and angular CVs
logical         :: ExactConstraints = .false.
integer         :: ALMaxIter
real(DEVDP)     :: ALTol(2),ALMu(2),ALMuMax(2),ALMuFactor,ALContract,ALRcond

! Projected constraints. Distances precede angular CVs in the tolerance array.
logical         :: ProjectedConstraints = .false.
integer         :: ProjRestoreMaxIter,ProjRestoreMaxLS,ProjLSMaxIter
real(DEVDP)     :: ProjTol(2),ProjRcond,ProjRestoreTol,ProjRestoreMaxStep,ProjRestoreArmijo
real(DEVDP)     :: ProjMaxStep,ProjCorrRatio,ProjLSShrink,ProjArmijo,ProjSDScale,ProjCurvatureTol

integer         :: OptimizationMethod
integer         :: NOptSteps                ! max number of steps
integer         :: OutSamples               ! how often write results
integer         :: TrajSamples              ! how often write trajectory
integer         :: DrvSteps                 ! slowly increase a force constant for restraints

! maximum number of steps is nsteps - this is becuase of change of restraints etc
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

!-------------------------------------------------------------------------------
type(XYZFILE_TYPE)  :: OptTrajFile

!-------------------------------------------------------------------------------
! statistics
integer(8)      :: NumberOfRuns        = 0   ! total number of geometry optimizations
integer(8)      :: NumberOfFailedRuns  = 0   ! total number of failed geometry optimizations
integer(8)      :: NumberOfGrdEvals    = 0   ! total number of gradient evaluations

end module ffdev_geoopt_dat
