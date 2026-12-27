! ==============================================================================
! This file is part of FFDevel.
!    Copyright (C) 2026 Petr Kulhanek, kulhanek@chemi.muni.cz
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

module ffdev_geoopt_control

use ffdev_sizes
use ffdev_constants
use ffdev_variables
use ffdev_control_utils

implicit none
contains

!===============================================================================
!-------------------------------------------------------------------------------
!===============================================================================

subroutine ffdev_geoopt_ctrl_minimize(fin)

    use ffdev_geoopt_dat
    use ffdev_geoopt
    use prmfile
    use ffdev_utils

    implicit none
    type(PRMFILE_TYPE)               :: fin
    ! --------------------------------------------
    character(len=PRMFILE_MAX_VALUE) :: string
    character(16),parameter          :: legacy_names(0:1) = [character(16) :: 'al','projected']
    ! --------------------------------------------------------------------------

    call ffdev_geoopt_set_default

    call ffdev_ctrl_open_section(fin,'minimize')

    call ffdev_ctrl_read_keyitem(fin,'Energy minimization method (method)',MINIMIZATION_NAMES,OptimizationMethod)
    call ffdev_ctrl_read_keyitem(fin,'Restraint mode (rstmode)',RSTMODE_NAMES,RstMode)
    if( RstMode == RSTMODE_CONSTRAINTS ) then
        call ffdev_ctrl_read_keyitem(fin,'Constraint method (cstmode)',CONSTRAINTS_NAMES,CstMode)
    else if( prmfile_find_key(fin,'cstmode',string) ) then
        call ffdev_utils_exit(DEV_ERR,1,'cstmode requires rstmode constraints!')
    end if

    ! minimization criteria
    call ffdev_ctrl_read_positive_integer(fin,'Maximum of minimization steps (steps)',NOptSteps)

    call ffdev_ctrl_read_positive_real8(fin,'Maximal value of RMSDG (maxrmsg)',MaxRMSG,fmt='E16.8')

    call ffdev_ctrl_read_positive_real8(fin,'Max gradient component (maxg)',MaxG,fmt='E16.8')

    call ffdev_ctrl_read_real8(fin,'Min energy change (minenergychange)',MinEnergyChange,'E16.8')

    call ffdev_ctrl_read_logical(fin,'Print final gradient (printfinalgrad)',PrintFinalGradient)

    call ffdev_ctrl_read_integer(fin,'Energy summary samples (outsamples)',OutSamples,'I12')
    call ffdev_ctrl_check_integer('minimize','outsamples',OutSamples,0,CND_GE)
    if( OutSamples .eq. 0 ) OutSamples = -1

    call ffdev_ctrl_read_positive_integer(fin,'Trajectory samples (trajsamples)',TrajSamples)

    call ffdev_ctrl_read_integer(fin,'Number of driving steps (drvsteps)',DrvSteps,'I12')

    if( DrvSteps .gt. NOptSteps ) then
        if( RstMode == RSTMODE_CONSTRAINTS ) then
            call ffdev_utils_exit(DEV_ERR,1,'drvsteps exceeds steps. Set drvsteps=0 for constraints!')
        end if
        call ffdev_utils_exit(DEV_ERR,1,'drvsteps has to be smaller than or equal to steps!')
    end if

    call ffdev_geoopt_ctrl_opt_method(fin)
    if( RstMode == RSTMODE_CONSTRAINTS ) then
        select case(CstMode)
            case(CONSTRAINTS_AL)
                call ffdev_geoopt_ctrl_al_constraints(fin)
            case(CONSTRAINTS_PC)
                call ffdev_geoopt_ctrl_projected_constraints(fin)
        end select
    end if

end subroutine ffdev_geoopt_ctrl_minimize

!===============================================================================
! subroutine ffdev_geoopt_ctrl_al_constraints
!
! Read augmented Lagrangian controls from fin. Convert angular tolerances
! between degrees in the control file and radians in the optimizer.
!===============================================================================

subroutine ffdev_geoopt_ctrl_al_constraints(fin)

    use ffdev_geoopt_dat
    use prmfile
    use ffdev_utils

    implicit none
    type(PRMFILE_TYPE),intent(inout) :: fin
    ! -------------------------------------------
    real(DEVDP)                      :: angtol_deg
    ! --------------------------------------------------------------------------

    call ffdev_ctrl_open_section(fin,'al-constraints')
    call ffdev_ctrl_read_positive_integer(fin,'Maximum AL iterations (al_maxiter)',ALMaxIter)
    call ffdev_ctrl_read_positive_real8(fin,'Distance tolerance (al_disttol)',ALTol(1))
    angtol_deg = ALTol(2)*DEV_R2D
    call ffdev_ctrl_read_positive_real8(fin,'Angular tolerance (al_angtol)',angtol_deg)
    ALTol(2) = angtol_deg*DEV_D2R

    call ffdev_ctrl_read_positive_real8(fin,'Initial distance penalty (al_mu_dist)',ALMu(1))
    call ffdev_ctrl_read_positive_real8(fin,'Initial angular penalty (al_mu_ang)',ALMu(2))
    call ffdev_ctrl_read_positive_real8(fin,'Penalty increase (al_mu_factor)',ALMuFactor)
    call ffdev_ctrl_read_positive_real8(fin,'Max distance penalty (al_mu_max_dist)',ALMuMax(1))
    call ffdev_ctrl_read_positive_real8(fin,'Max angular penalty (al_mu_max_ang)',ALMuMax(2))
    call ffdev_ctrl_read_positive_real8(fin,'Contraction target (al_contract)',ALContract,.true.)
    call ffdev_ctrl_read_positive_real8(fin,'Relative rank cutoff (al_rcond)',ALRcond,.true.)
    if( any(ALMuMax < ALMu) ) call ffdev_utils_exit(DEV_ERR,1,'AL penalty maximum below initial penalty!')
    if( ALMuFactor <= 1 ) call ffdev_utils_exit(DEV_ERR,1,'al_mu_factor must exceed one!')

end subroutine ffdev_geoopt_ctrl_al_constraints

!===============================================================================
! subroutine ffdev_geoopt_ctrl_projected_constraints
!
! Read projected controls from fin. Convert angular tolerances
! between degrees in the control file and radians in the optimizer.
!===============================================================================

subroutine ffdev_geoopt_ctrl_projected_constraints(fin)

    use ffdev_geoopt_dat
    use prmfile

    implicit none
    type(PRMFILE_TYPE),intent(inout) :: fin
    ! -------------------------------------------
    real(DEVDP)                      :: angtol_deg
    ! --------------------------------------------------------------------------

    call ffdev_ctrl_open_section(fin,'projected-constraints')
    call ffdev_ctrl_read_positive_real8(fin,'Distance tolerance (proj_disttol)',ProjTol(1))
    angtol_deg = ProjTol(2)*DEV_R2D
    call ffdev_ctrl_read_positive_real8(fin,'Angular tolerance (proj_angtol)',angtol_deg)
    ProjTol(2) = angtol_deg*DEV_D2R

    call ffdev_ctrl_read_positive_real8(fin,'Rank cutoff (proj_rcond)',ProjRcond,.true.)
    call ffdev_ctrl_read_positive_real8(fin,'Restore factor (proj_restore_tol)',ProjRestoreTol,.true.)
    call ffdev_ctrl_read_positive_integer(fin,'proj_restore_maxiter',ProjRestoreMaxIter)
    call ffdev_ctrl_read_positive_integer(fin,'proj_restore_maxls',ProjRestoreMaxLS)
    call ffdev_ctrl_read_positive_real8(fin,'Maximum correction (proj_restore_maxstep)',ProjRestoreMaxStep)
    call ffdev_ctrl_read_positive_real8(fin,'Merit Armijo (proj_restore_armijo)',ProjRestoreArmijo,.true.)
    call ffdev_ctrl_read_positive_real8(fin,'Maximum step (proj_maxstep)',ProjMaxStep)
    call ffdev_ctrl_read_positive_real8(fin,'Correction ratio (proj_corr_ratio)',ProjCorrRatio,.true.)
    call ffdev_ctrl_read_positive_integer(fin,'proj_ls_maxiter',ProjLSMaxIter)
    call ffdev_ctrl_read_positive_real8(fin,'Shrink factor (proj_ls_shrink)',ProjLSShrink,.true.)
    call ffdev_ctrl_read_positive_real8(fin,'Energy Armijo (proj_armijo)',ProjArmijo,.true.)
    call ffdev_ctrl_read_positive_real8(fin,'SD scale (proj_sd_scale)',ProjSDScale)
    call ffdev_ctrl_read_positive_real8(fin,'Curvature cutoff (proj_curvature_tol)',ProjCurvatureTol,.true.)

end subroutine ffdev_geoopt_ctrl_projected_constraints

!===============================================================================
! subroutine ffdev_geoopt_ctrl_opt_method
!===============================================================================

subroutine ffdev_geoopt_ctrl_opt_method(fin)

    use prmfile
    use ffdev_geoopt_dat

    implicit none
    type(PRMFILE_TYPE)  :: fin
    ! --------------------------------------------------------------------------

    select case(OptimizationMethod)
        case(MINIMIZATION_STEEPEST_DESCENT)
            call ffdev_geoopt_ctrl_sd_method(fin)
        case(MINIMIZATION_LBFGS)
            call ffdev_geoopt_ctrl_lbfgs_method(fin)
    end select

end subroutine ffdev_geoopt_ctrl_opt_method

!===============================================================================
! subroutine ffdev_geoopt_ctrl_sd_method
!===============================================================================

subroutine ffdev_geoopt_ctrl_sd_method(fin)

    use ffdev_geoopt_dat
    use prmfile

    implicit none
    type(PRMFILE_TYPE)  :: fin
    ! --------------------------------------------------------------------------

    call ffdev_ctrl_open_section(fin,'steepest-descent')

    call ffdev_ctrl_read_positive_real8(fin,'Initial step size (initialstepsize)',InitialStepSize,fmt='F21.8')

    call ffdev_ctrl_read_positive_real8(fin,'Maximal step size (maximalstepsize)',MaximalStepSize,fmt='F21.8')

    call ffdev_ctrl_read_real8(fin,'Accept ratio (acceptratio)',AcceptRatio,'F16.3')
    call ffdev_ctrl_check_real8('steepest-descent','acceptratio',AcceptRatio,1.0d0,CND_GE,'F16.3')

    call ffdev_ctrl_read_positive_real8(fin,'Reject ratio (rejectratio)',RejectRatio,.true.,'F16.3')

    call ffdev_ctrl_read_logical(fin,'Adaptive step (adaptivestep)',AdaptiveStep)

end subroutine ffdev_geoopt_ctrl_sd_method

!===============================================================================
! subroutine ffdev_geoopt_ctrl_lbfgs_method
!===============================================================================

subroutine ffdev_geoopt_ctrl_lbfgs_method(fin)

    use prmfile
    use ffdev_geoopt_dat

    implicit none
    type(PRMFILE_TYPE)  :: fin
    ! --------------------------------------------------------------------------

    call ffdev_ctrl_open_section(fin,'l-bfgs')

    call ffdev_ctrl_read_positive_integer(fin,'Num of corrections (numofcorrections)',NumberOfCorrections)

end subroutine ffdev_geoopt_ctrl_lbfgs_method

!===============================================================================
!-------------------------------------------------------------------------------
!===============================================================================

subroutine ffdev_geoopt_ctrl_files(fin)

    use prmfile
    use ffdev_geoopt_dat
    use ffdev_utils

    implicit none
    type(PRMFILE_TYPE)  :: fin
    ! -----------------------------------------------------------------------------

    write(DEV_OUT,'(/,a)') '=== [files] ===================================================================='

    if(.not. prmfile_open_section(fin,'files')) then
        if( len(OptTopName) .eq. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Topology (topology) is not specified!')
        end if
        write (DEV_OUT,10) trim(OptTopName)
        if( len(OptCrdName) .eq. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Input coordinates (input) are required!')
        end if
        write (DEV_OUT,20) trim(OptCrdName)
        call ffdev_ctrl_print_default_stritem('Final coordinate file (final)',OptRstName)
        call ffdev_ctrl_print_default_logical('Write final file as pts (ptsformat)',OptRstInPtsFormat)
        call ffdev_ctrl_print_default_stritem('Trajectory file (trajectory)',OptTrajName)
        return
    end if

    ! topology file
    if(.not. prmfile_get_string_by_key(fin,'topology', OptTopName)) then
        call ffdev_utils_exit(DEV_ERR,1,'Topology (topology) is not specified!')
    end if
    write (DEV_OUT,10) trim(OptTopName)

    ! input file
    if(.not. prmfile_get_string_by_key(fin,'input', OptCrdName)) then
        call ffdev_utils_exit(DEV_ERR,1,'Input coordinates (input) are required!')
    end if
    write (DEV_OUT,20) trim(OptCrdName)

    call ffdev_ctrl_read_stritem(fin,'Final coordinate file (final)',OptRstName)
    call ffdev_ctrl_read_logical(fin,'Write final file as pts (ptsformat)',OptRstInPtsFormat)
    call ffdev_ctrl_read_stritem(fin,'Trajectory file (trajectory)',OptTrajName)

    return

10 format('Topology file (topology)               = ',a)
20 format('Initial coordinate file (input)        = ',a)

end subroutine ffdev_geoopt_ctrl_files

!===============================================================================
!-------------------------------------------------------------------------------
!===============================================================================

end module ffdev_geoopt_control
