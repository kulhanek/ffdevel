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

module ffdev_ffopt

use ffdev_sizes
use ffdev_err_siareg
use ffdev_constants
use ffdev_variables

implicit none

interface
    ! nlop interfaces
    subroutine nlo_create(id,method,nprms)
        integer(8)      :: id
        integer(4)      :: method
        integer(4)      :: nprms
    end subroutine nlo_create

    subroutine nlo_set_initial_step(ret,id,dx)
        integer(4)      :: ret
        integer(8)      :: id
        real(8)         :: dx(*)
    end subroutine nlo_set_initial_step

    subroutine nlo_set_initial_step1(ret,id,dx)
        integer(4)      :: ret
        integer(8)      :: id
        real(8)         :: dx
    end subroutine nlo_set_initial_step1

    subroutine nlo_set_maxeval(ret,id,v)
        integer(4)      :: ret
        integer(8)      :: id
        integer(4)      :: v
    end subroutine nlo_set_maxeval

    subroutine nlo_set_stopval(ret,id,v)
        integer(4)      :: ret
        integer(8)      :: id
        real(8)         :: v
    end subroutine nlo_set_stopval

    subroutine nlo_set_ftol_abs(ret,id,v)
        integer(4)      :: ret
        integer(8)      :: id
        real(8)         :: v
    end subroutine nlo_set_ftol_abs

    ! ==========================================================================
    ! nlo_set_xtol_rel sets relative parameter tolerance v for optimizer id.
    ! ret receives the NLopt status code.
    ! ==========================================================================
    subroutine nlo_set_xtol_rel(ret,id,v)
        integer(4),intent(out)  :: ret
        integer(8),intent(in)   :: id
        real(8),intent(in)      :: v
    end subroutine nlo_set_xtol_rel

    subroutine nlo_set_lower_bounds(ret,id,v)
        integer(4)      :: ret
        integer(8)      :: id
        real(8)         :: v(*)
    end subroutine nlo_set_lower_bounds

    subroutine nlo_set_upper_bounds(ret,id,v)
        integer(4)      :: ret
        integer(8)      :: id
        real(8)         :: v(*)
    end subroutine nlo_set_upper_bounds

    subroutine nlo_set_min_objective(ret,id,fce,d)
        integer(4)                  :: ret
        integer(8)                  :: id
        external                    :: fce
        integer(4)                  :: d
    end subroutine nlo_set_min_objective

    subroutine nlo_optimize(ret,id,x,f)
        integer(4)      :: ret
        integer(8)      :: id
        real(8)         :: x(*)
        real(8)         :: f
    end subroutine nlo_optimize

    subroutine nlo_destroy(id)
        integer(8)      :: id
    end subroutine nlo_destroy

    ! shark interfaces
    subroutine shark_create1(nactparms,method,initial_step,initial_params)
        integer(4)      :: nactparms
        integer(4)      :: method
        real(8)         :: initial_step
        real(8)         :: initial_params(*)
    end subroutine shark_create1

    subroutine shark_dostep1(error)
        real(8)         :: error
    end subroutine shark_dostep1

    subroutine shark_getsol1(params)
        real(8)         :: params(*)
    end subroutine shark_getsol1

    subroutine shark_destroy1()
    end subroutine shark_destroy1

    subroutine shark_set_rngseed1(seed)
        integer(4)      :: seed
    end subroutine shark_set_rngseed1

end interface

contains

!===============================================================================
! subroutine ffdev_ffopt_set_default
!===============================================================================

subroutine ffdev_ffopt_set_default()

    use ffdev_ffopt_dat

    implicit none
    include 'nlopt.f'
    ! --------------------------------------------------------------------------

! === [minimize] ===============================================================
    OptimizationMethod  = MINIMIZATION_NLOPT
    NOptSteps           =  10000      ! max number of steps
    OutSamples          =    20      ! how often write results
    IntSamples          =   100

! maximum number of steps is nsteps - this is because of change of restraints etc
    MaxRMSG             = 0.001d0
    MaxG                = 0.001d0
    MinErrorChange      = -1   ! if negative number - this test is switched off
    PrintFinalGradient  = .false.

! === [steepest-descent] =======================================================
    InitialStepSize     = 0.001
    MaximalStepSize     = 0.010
    AcceptRatio         = 1.2000
    RejectRatio         = 0.5000
    AdaptiveStep        = .true.

! === [L-BFGS] =================================================================
    NumberOfCorrections = 20

! === [NLOPT] ==================================================================
    NLOpt_Method        = NLOPT_LN_COBYLA
    NLOpt_XTolRel       = 1.0d-8
    NLOpt_InitialStep   = 0.1d0
    NLOpt_SingleIStep   = .false.

! === [Shark] ==================================================================
    Shark_Method            = SHARK_CMA_ES
    Shark_InitialStep       = 0.1d0
    Shark_EnableBoxing      = .true.
    Shark_NRuns             = 1
    Shark_ParameterGuess    = SHARK_GUESS_RANDOMIZE
    Shark_BestSolution      = SHARK_BESTSOL_LOWEST

end subroutine ffdev_ffopt_set_default

!===============================================================================
! subroutine ffdev_ffopt_setup_rng
!===============================================================================

subroutine ffdev_ffopt_setup_rng(seed)

    use iso_fortran_env, only: int64

    implicit none
    integer,intent(in)  :: seed
    integer             :: i,n
    integer,allocatable :: state(:)
    ! --------------------------------------------------------------------------

    ! Expand the scalar seed to the compiler's required Fortran RNG state size.
    call random_seed(size=n)
    allocate(state(n))
    state(1) = seed
    do i=2,n
        state(i) = int(mod(48271_int64 * state(i-1),2147483647_int64))
    end do
    call random_seed(put=state)

    call shark_set_rngseed1(seed)
    ! call shark_set_rngseed3(seed)

end subroutine ffdev_ffopt_setup_rng

!===============================================================================
! subroutine ffdev_ffopt_single_point
!===============================================================================

subroutine ffdev_ffopt_single_point()

    use ffdev_ffopt_dat
    use ffdev_parameters_dat
    use ffdev_parameters
    use ffdev_utils
    use ffdev_targetset
    use ffdev_targetset_dat
    use ffdev_errors

    implicit none
    integer             :: alloc_stat, bmethod
    real(DEVDP)         :: errfcetot
    ! --------------------------------------------------------------------------

    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'FF Single Point', ':')

    allocate(FFParams(nactparms), FFParamsGrd(nactparms), stat=alloc_stat)
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate data for FF sp!')
    end if

    bmethod = OptimizationMethod
    OptimizationMethod = MINIMIZATION_SINGLE_POINT

    ! get initial parameters
    call ffdev_parameters_gather(FFParams)

    ! get error
    call ffdev_err_siareg_begin()
    call ffdev_parameters_error_only(FFParams,errfcetot,.false.)

    ! print error statistics
    call ffdev_ffopt_summary_event(SMMLOG_FINAL,errfcetot)

    ! write error
    write(DEV_OUT,*)
    call write_header(.true.)
    call write_results(0,errfcetot,0.0d0,0.0d0,.true.)

    deallocate(FFParams,FFParamsGrd)

    OptimizationMethod = bmethod

end subroutine ffdev_ffopt_single_point

!===============================================================================
! subroutine ffdev_ffopt_run
!===============================================================================

subroutine ffdev_ffopt_run()

    use ffdev_ffopt_dat
    use ffdev_parameters_dat
    use ffdev_parameters
    use ffdev_utils
    use ffdev_targetset
    use ffdev_targetset_dat
    use ffdev_errors
    use ffdev_timers

    implicit none
    integer :: alloc_stat
    ! --------------------------------------------------------------------------

    call ffdev_timers_start_timer(FFDEV_FFOPT_TIMER)

    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'FF Parameter Optimization', ':')

    if( nactparms .le. 0 ) then
        write(DEV_OUT,*)
        write(DEV_OUT,'(A)') ' >>> INFO: No active parameters, exiting ffopt ...'
        return
    end if

    allocate(FFParams(nactparms), FFParamsGrd(nactparms), stat=alloc_stat)
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate data for FF optimization!')
    end if

    ! get initial parameters
    call ffdev_parameters_gather(FFParams)

    ! initial statistics
    call ffdev_err_siareg_begin()
    call ffdev_parameters_error_only(FFParams,FFError,.false.)
    call ffdev_ffopt_summary_event(SMMLOG_INITIAL,FFError,combined=OptimizationMethod == MINIMIZATION_SHARK)

    write(DEV_OUT,*)
    write(DEV_OUT,1)
    call ffdev_utils_heading(DEV_OUT,'Optimization',':')
    write(DEV_OUT,1)

    FFOptFceEvals = 0

    CurrentProgRP = 1

    select case(OptimizationMethod)
        case(MINIMIZATION_STEEPEST_DESCENT)
            call write_header(.true.)
            call opt_steepest_descent
        case(MINIMIZATION_LBFGS)
            call write_header(.true.)
            call opt_lbfgs
        case(MINIMIZATION_NLOPT)
            call write_header(.true.)
            call opt_nlopt
        case(MINIMIZATION_SHARK)
            if( Shark_NRuns .eq. 1 ) then
                ! it has own header
                call opt_shark
            else
                call opt_shark_nruns
            end if
        case default
            call ffdev_utils_exit(DEV_ERR,1,'OptimizationMethod not implemented in ffdev_ffopt_run!')
    end select

    CurrentProgRP = 1

    if( OptimizationMethod == MINIMIZATION_SHARK .and. Shark_NRuns > 1 ) then
        ! opt_shark_nruns has already evaluated the selected solution.
        call ffdev_ffopt_summary_event(SMMLOG_FINAL,FFError,combined=.true.)
    else
        call ffdev_parameters_error_only(FFParams,FFError,.false.)
        call ffdev_ffopt_summary_event(SMMLOG_FINAL,FFError)
    end if

    deallocate(FFParams,FFParamsGrd)

    call ffdev_timers_stop_timer(FFDEV_FFOPT_TIMER)

 1 format('# ==============================================================================')

end subroutine ffdev_ffopt_run

!===============================================================================
! ffdev_ffopt_summary_event collects physical SIA once for logmode, completes
! the baseline errfcetot when preparing a stage, and writes reports. combined
! selects the common output stem after stochastic trial selection.
!===============================================================================

subroutine ffdev_ffopt_summary_event(logmode,errfcetot,combined)

    use ffdev_targetset_dat
    use ffdev_errors
    use ffdev_utils
    use ffdev_parameters_dat
    use ffdev_parameters
    use ffdev_errors_dat
    use ffdev_ffopt_dat

    implicit none
    integer,intent(in)          :: logmode
    real(DEVDP),intent(inout)   :: errfcetot
    logical,optional,intent(in) :: combined
    ! --------------------------------------------
    character(len=MAX_PATH) :: sname,stem
    character(len=MAX_PATH) :: pname
    integer                 :: k
    logical                 :: regularized
    character(len=MAX_PATH) :: progname
    ! --------------------------------------------------------------------------

    stem = ''
    regularized = any([(ErrorFceList(k)%ErrFce%Section == 'siareg' .and. &
                        ErrorFceList(k)%ErrFce%Enabled,k=1,NumOfErrorFces)])

    if( SaveSumLogs ) then
        select case(logmode)
            case(SMMLOG_INITIAL)
                write(progname,10) CurrentProgID, CurrentProgRP
                ! Keep the common baseline separate from the first Shark trial.
                if( regularized .and. present(combined) ) then
                    if( combined ) write(progname,11) CurrentProgID
                end if
                stem = trim(SaveSumLogsPath)//'/'//trim(progname)//'-0.initial'
                write(DEV_OUT,*)

            case(SMMLOG_INTERMEDIATE)
                write(progname,10) CurrentProgID, CurrentProgRP
                stem = trim(SaveSumLogsPath)//'/'//trim(progname)//'-1.intermediate'

            case(SMMLOG_FINAL)
                write(progname,10) CurrentProgID, CurrentProgRP
                if( present(combined) ) then
                    if( combined ) write(progname,11) CurrentProgID
                end if
                stem = trim(SaveSumLogsPath)//'/'//trim(progname)//'-2.final'
                write(DEV_OUT,*)

            case(SMMLOG_BEST)
                write(progname,11) CurrentProgID
                stem = trim(SaveSumLogsPath)//'/'//trim(progname)//'-3.best'
                write(DEV_OUT,*)
        end select

    end if

    ! Finish the complete objective before logging it or starting a solver.
    if( regularized ) call ffdev_ffopt_process_sia(logmode,errfcetot,stem)

    if( SaveSumLogs ) then
        sname = trim(stem)//'.log'
        pname = trim(stem)//'.prms'
        write(DEV_OUT,30) trim(sname)

        ! write parameters
        call ffdev_parameters_save(pname)

        ! write summlog
        call ffdev_utils_open(DEV_ERRSUMLOG,sname,'U')
        DEV_OUT = DEV_ERRSUMLOG

        ! print all parameters
        call ffdev_parameters_print_parameters(PARAMS_SUMMARY_FULL)

        ! print only active
        call ffdev_parameters_print_parameters(PARAMS_SUMMARY_OPTIMIZED)

        write(DEV_OUT,*)
        write(DEV_OUT,1)
        select case(logmode)
            case(SMMLOG_INITIAL)
                call ffdev_utils_heading(DEV_OUT,'Initial Error Summary',':')
            case(SMMLOG_INTERMEDIATE)
                call ffdev_utils_heading(DEV_OUT,'Intermediate Error Summary',':')
            case(SMMLOG_FINAL)
                call ffdev_utils_heading(DEV_OUT,'Final Error Summary',':')
            case(SMMLOG_BEST)
                call ffdev_utils_heading(DEV_OUT,'Best Error Summary',':')
        end select
        write(DEV_OUT,1)

    ! scaling weighting factors

        write(DEV_OUT,*)
        write(DEV_OUT,200,ADVANCE='NO')
        call ffdev_errors_ffopt_header_II
        write(DEV_OUT,*)

        write(DEV_OUT,40,ADVANCE='NO')
        call ffdev_errors_ffopt_header_scale_fac
        write(DEV_OUT,*)

        write(DEV_OUT,42,ADVANCE='NO')
        call ffdev_errors_ffopt_header_weight
        write(DEV_OUT,*)

        write(DEV_OUT,44,ADVANCE='NO')
        call ffdev_errors_ffopt_header_emode
        write(DEV_OUT,*)

        write(DEV_OUT,200,ADVANCE='NO')
        call ffdev_errors_ffopt_header_II
        write(DEV_OUT,*)

! error domains
        write(DEV_OUT,100,ADVANCE='NO')
        call ffdev_errors_ffopt_header_I
        write(DEV_OUT,*)

        write(DEV_OUT,200,ADVANCE='NO')
        call ffdev_errors_ffopt_header_II
        write(DEV_OUT,*)

        write(DEV_OUT,300,ADVANCE='NO') errfcetot
        call ffdev_errors_ffopt_results()
        write(DEV_OUT,*)

        ! print error statistics
        call ffdev_errors_summary(logmode)

        close(DEV_ERRSUMLOG)

        ! restore output stream
        DEV_OUT = DEV_STD_OUTPUT

    else
        call ffdev_errors_summary(logmode)
    end if
    if( .not. regularized .and. ffdev_errors_sia_requested() ) call ffdev_ffopt_process_sia(logmode,errfcetot,stem)

  1 format('# ==============================================================================')
 10 format('errorsum-',I3.3,'-',I3.3)
 11 format('errorsum-',I3.3)
 30 format('>>> Error summary written to: ',A)

 40 format('# Scale factor ')
 42 format('# Weight       ')
 44 format('# Mode         ')

100 format('#         Error')
200 format('# -------------')
300 format(E15.5)

end subroutine ffdev_ffopt_summary_event

! ==============================================================================
! ffdev_ffopt_process_sia routes physical diagnostics to stem.sia or standard output.
! logmode identifies the event, total receives the initial prior increment.
! ==============================================================================
subroutine ffdev_ffopt_process_sia(logmode,total,stem)
    use ffdev_targetset_dat, only: SaveSumLogs
    use ffdev_errors
    use ffdev_sia_dat, only: SIA_SPECTRUM
    use ffdev_sia_analysis, only: ffdev_sia_compare
    use ffdev_utils
    use ffdev_ffopt_dat
    use ffdev_parameters_dat
    implicit none
    integer,intent(in)          :: logmode
    real(DEVDP),intent(inout)   :: total
    character(*),intent(in)     :: stem
    ! -------------------------------------------
    type(SIA_BLOCK),allocatable :: blocks(:)
    type(SIA_SPECTRUM)          :: fit
    character(32)               :: failed(NumOfErrorFces)
    integer                     :: nb
    ! --------------------------------------------------------------------------
    if( SaveSumLogs ) then
        call ffdev_utils_open(DEV_ERRSUMLOG,trim(stem)//'.sia','U')
        DEV_OUT = DEV_ERRSUMLOG
    end if
    call ffdev_errors_sia_collect(blocks,nb,failed)
    call ffdev_err_siareg_event(blocks(:nb),failed,logmode,total)
    call ffdev_sia_compare(blocks(:nb),fit)
    if( allocated(fit%sigma) ) then
        call ffdev_errors_sia_regularization(blocks(1)%ids,fit)
        call ffdev_err_siareg_modes(blocks(1)%ids,fit)
    end if
    if( SaveSumLogs ) then
        close(DEV_ERRSUMLOG)
        DEV_OUT = DEV_STD_OUTPUT
        write(DEV_OUT,'(2a)') '>>> SIA summary written to: ',trim(stem)//'.sia'
    end if
end subroutine ffdev_ffopt_process_sia

!===============================================================================
! The last evaluation may be a finite-difference perturbation or a trial point.
!===============================================================================

subroutine ffdev_ffopt_intermediate_summary()

    use ffdev_ffopt_dat
    use ffdev_parameters
    use ffdev_errors_dat

    implicit none
    real(DEVDP) :: summary_error

    call ffdev_parameters_error_only(FFParams,summary_error,.false.)
    call ffdev_ffopt_summary_event(SMMLOG_INTERMEDIATE,summary_error)

end subroutine ffdev_ffopt_intermediate_summary

!===============================================================================
! subroutine opt_steepest_descent
!===============================================================================

subroutine opt_steepest_descent()

    use ffdev_ffopt_dat
    use ffdev_utils
    use ffdev_errors_dat
    use ffdev_parameters_dat
    use ffdev_parameters

    implicit none
    integer                 :: istep,alloc_status
    real(DEVDP)             :: rmsg, maxgrad, lasterror, stepsize
    real(DEVDP),allocatable :: tmp_xg1(:),tmp_xg2(:)
    ! --------------------------------------------------------------------------

    lasterror  = 0.0d0
    stepsize    = InitialStepSize

    ! allocate working array
    allocate(tmp_xg1(nactparms), tmp_xg2(nactparms), &
             stat=alloc_status)
    if( alloc_status .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate data for SD optimization!')
    end if

    tmp_xg1(:) = FFParams(:)

    do istep = 1, NOptSteps

        !===============================================================================
        ! get fit error
        call ffdev_parameters_error(FFParams,FFError,FFParamsGrd)

        !===============================================================================
        ! check all criteria
        rmsg = ffdev_fopt_rmsg(FFParamsGrd,maxgrad)

        if( istep .ne. 1 .and. abs(FFError - lasterror) .le. MinErrorChange ) then
            write(DEV_OUT,'(/,a,E16.10)') ' >>> INFO: Last error change      : ', abs(FFError - lasterror)
            write(DEV_OUT,'(a,E16.10)')   ' >>> INFO: Error change threshold : ', MinErrorChange
            write(DEV_OUT,'(a,/)') ' >>> INFO: Error change is below threshold! Minimization was stopped.'
            exit
        end if

        if( abs(maxgrad) .le. MaxG .and. rmsg .le. MaxRMSG ) then
            write(DEV_OUT,'(/,a,E16.10)') ' >>> INFO: RMS of gradient                  : ', rmsg
            write(DEV_OUT,'(a,E16.10)')   ' >>> INFO: RMS of gradient threshold        : ', MaxRMSG
            write(DEV_OUT,'(a,E16.10)')   ' >>> INFO: Max gradient component           : ', abs(maxgrad)
            write(DEV_OUT,'(a,E16.10)')   ' >>> INFO: Max gradient component threshold : ', MaxG
            write(DEV_OUT,'(a,E16.10)')   ' >>> INFO: Last error change                : ', abs(FFError - lasterror)
            write(DEV_OUT,'(a,/)') ' >>> INFO: Gradient thresholds were satisfied! Minimization was stopped.'
            exit
        end if

        !===============================================================================

        if( IntSamples .gt. 0 ) then
            if( mod(istep,IntSamples) .eq. 0 ) then
                call ffdev_ffopt_intermediate_summary()
            end if
        end if

        ! print [intermediate] results (master node only)
        call write_results(istep,FFError,rmsg,maxgrad,.false.)

        ! if this is last step do not update coordinates and exit cycle
        if( istep .eq. NOptSteps ) exit

        !===============================================================================
        ! correct step size and do steepest-descent minimization

        if( AdaptiveStep .and. istep .ne. 1 .and. FFError .lt. lasterror ) then
            stepsize = stepsize * AcceptRatio
            if( stepsize .gt. MaximalStepSize ) then
                stepsize = MaximalStepSize
            end if
            tmp_xg1(:)      = FFParams(:)
            tmp_xg2(:)      = FFParamsGrd(:)
            lasterror       = FFError
            FFParams(:)     = FFParams(:) - FFParamsGrd(:)*stepsize/sqrt(rmsg)
            !write(DEV_OUT,'(/,a,I10,a)') '>>> INFO: Minimization step ',istep,' was accepted!'
        else if ( adaptivestep .and. istep .ne. 1 .and. FFError .ge. lasterror ) then
            ! go back and try smaller step
            stepsize = stepsize * RejectRatio
            FFParams(:)       = tmp_xg1(:)
            FFParamsGrd(:)    = tmp_xg2(:)
            rmsg = ffdev_fopt_rmsg(FFParamsGrd,maxgrad)
            FFParams(:)       = FFParams(:) - FFParamsGrd(:)*stepsize/sqrt(rmsg)
            !write(DEV_OUT,'(/,a,I10,a)') '>>> INFO: Minimization step ',istep,' was rejected!'
        else
            ! first step
            tmp_xg1(:)      = FFParams(:)
            tmp_xg2(:)      = FFParamsGrd(:)
            lasterror       = FFError
            FFParams(:)     = FFParams(:) - FFParamsGrd(:)*stepsize/sqrt(rmsg)
        end if

    end do

    !===============================================================================
    if( istep .le. NOptSteps ) then
        write(DEV_OUT,*)
        call ffdev_utils_heading(DEV_OUT,'Final results', '-')
    else
        write(DEV_OUT,'(/,a)') ' >>> INFO: Maximum number of minimization steps was reached!'
        write(DEV_OUT,'(a,/)') ' >>> WARNING: Minimization was not completed!'
        call ffdev_utils_heading(DEV_OUT,'Intermediate results', '-')
    end if
    call write_header(.false.)
    ! write final results
    call write_results(istep,FFError,rmsg,maxgrad,.true.) ! results to stdout

    if( PrintFinalGradient ) then
        write(DEV_OUT,*)
        call ffdev_utils_heading(DEV_OUT,'Final gradient', '-')
        call ffdev_ffopt_print_prms_grad()
    end if

end subroutine opt_steepest_descent

!===============================================================================
! subroutine opt_lbfgs
!===============================================================================

subroutine opt_lbfgs

    use ffdev_ffopt_dat
    use ffdev_utils
    use ffdev_errors_dat
    use ffdev_parameters_dat
    use ffdev_parameters
    use lbfgsmodule

    implicit none
    integer                 :: istep,alloc_status
    real(DEVDP)             :: rmsg, maxgrad, lasterror, eps, xtol
    integer                 :: iprint(2),iflag
    real(DEVDP),allocatable :: work(:)
    type(LBFGSCTX)          :: ctx
    ! --------------------------------------------------------------------------

    ! init required variables ====================
    lasterror     = 0.0d0
    iflag          = 0
    iprint(1)      = -1
    iprint(2)      = 1
    eps            = 1.0d-16
    xtol           = 1.0d-16   ! this is unrealistic criteria - we use xbp_own based on gradient

    ! allocate working array
    allocate(work(nactparms*(2*NumberOfCorrections+1)+2*NumberOfCorrections), &
             tmp_xg(nactparms), &
             stat=alloc_status)
    if( alloc_status .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate data for L-BFGS optimization!')
    end if

    ! perform minimization ========================
    do istep = 1, NOptSteps

        !===============================================================================
        ! get fit error
        call ffdev_parameters_error(FFParams,FFError,FFParamsGrd)

        !===============================================================================
        ! check all criteria
        rmsg = ffdev_fopt_rmsg(FFParamsGrd,maxgrad)

        if( istep .ne. 1 .and. abs(FFError - lasterror) .le. MinErrorChange ) then
            write(DEV_OUT,'(/,a,/)') ' >>> INFO: Error change is below treshold! Minimization was stoped.'
            write(DEV_OUT,'(a,E16.10)') ' >>> INFO: Last error change     : ', abs(FFError - lasterror)
            write(DEV_OUT,'(a,E16.10)') ' >>> INFO: Error change treshold : ', MinErrorChange
            exit
        end if

        if( abs(maxgrad) .le. MaxG .and. rmsg .le. MaxRMSG ) then
            write(DEV_OUT,'(/,a,/)') ' >>> INFO: Gradient tresholds were satisfied! Minimization was stoped.'
            write(DEV_OUT,'(a,E16.10)') ' >>> INFO: RMS of gradient                 : ', rmsg
            write(DEV_OUT,'(a,E16.10)') ' >>> INFO: RMS of gradient treshold        : ', MaxRMSG
            write(DEV_OUT,'(a,E16.10)') ' >>> INFO: Max gradient component          : ', abs(maxgrad)
            write(DEV_OUT,'(a,E16.10)') ' >>> INFO: Max gradient component treshold : ', MaxG
            write(DEV_OUT,'(a,E16.10)') ' >>> INFO: Last error change               : ', abs(FFError - lasterror)
            exit
        end if

        !===============================================================================
        if( IntSamples .gt. 0 ) then
            if( mod(istep,IntSamples) .eq. 0 ) then
                call ffdev_ffopt_intermediate_summary()
            end if
        end if

        ! print [intermediate] results (master node only)
        call write_results(istep,FFError,rmsg,maxgrad,.false.)

        ! if this is last step do not update coordinates and exit cycle
        if( istep .eq. NOptSteps ) exit

        !===============================================================================
        ! do L-BFGS minimization
        call LBFGS(nactparms, NumberOfCorrections, &
                   FFParams,FFError,FFParamsGrd, &
                   .false.,tmp_xg,iprint,eps,xtol,work,iflag,ctx)

        if( iflag .eq. 0 ) exit
        if( iflag .le. 0 ) then
            write(DEV_OUT,'(/,a,i2,/)') '>>> ERROR: Internal L-BFGS driver error! Code = ', iflag
            exit
        end if

        lasterror = FFError
    end do

    !===============================================================================
    if( istep .le. NOptSteps ) then
        write(DEV_OUT,*)
        call ffdev_utils_heading(DEV_OUT,'Final results', '-')
    else
        write(DEV_OUT,'(/,a)') ' >>> INFO: Maximum number of minimization steps was reached!'
        write(DEV_OUT,'(a,/)') ' >>> WARNING: Minimization was not completed!'
        call ffdev_utils_heading(DEV_OUT,'Intermediate results', '-')
    end if
    call write_header(.false.)
    ! write final results
    call write_results(istep,FFError,rmsg,maxgrad,.true.) ! results to stdout

    if( PrintFinalGradient ) then
        write(DEV_OUT,*)
        call ffdev_utils_heading(DEV_OUT,'Final gradient', '-')
        call ffdev_ffopt_print_prms_grad()
    end if

    deallocate(work,tmp_xg)

end subroutine opt_lbfgs

!===============================================================================
! subroutine opt_nlopt
! Optimize the active force field parameters using the configured NLopt method.
!===============================================================================

subroutine opt_nlopt

    use ffdev_ffopt_dat
    use ffdev_utils
    use ffdev_errors_dat
    use ffdev_parameters_dat
    use ffdev_parameters

    implicit none

    include 'nlopt.f'

    integer                 :: istep,alloc_status
    integer                 :: ires
    real(DEVDP)             :: final
    ! --------------------------------------------------------------------------

    NLoptID = 0
    call nlo_create(NLoptID,NLOpt_Method, nactparms)
    call nlo_set_maxeval(ires, NLoptID, NOptSteps)
    call nlo_set_stopval(ires,NLoptID,real(0.0,DEVDP))
    call nlo_set_ftol_abs(ires, NLoptID, real(MinErrorChange,DEVDP))

    ! COBYLA can keep shrinking its trust region when a flat objective never
    ! improves enough to trigger the objective change test.
    if( NLOpt_XTolRel .gt. 0.0d0 ) then
        call nlo_set_xtol_rel(ires,NLoptID,NLOpt_XTolRel)
        if( ires .ne. NLOPT_SUCCESS ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to set NLopt relative parameter tolerance!')
        end if
    end if

    ! allocate working array
    allocate(tmp_lb(nactparms),tmp_ub(nactparms),tmp_xg(nactparms), &
             tmp_dx(nactparms), stat=alloc_status)
    if( alloc_status .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate data for NLOPT optimization!')
    end if

    call ffdev_params_get_lower_bounds(tmp_lb)
    ! write(*,*) tmp_lb
    call nlo_set_lower_bounds(ires, NLoptID, tmp_lb)
    if( ires .ne. NLOPT_SUCCESS ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to set nlo_set_lower_bounds!')
    end if

    call ffdev_params_get_upper_bounds(tmp_ub)
    ! write(*,*) tmp_ub
    call nlo_set_upper_bounds(ires, NLoptID, tmp_ub)
    if( ires .ne. NLOPT_SUCCESS ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to set nlo_set_upper_bounds!')
    end if

    if( NLOpt_SingleIStep ) then
        call nlo_set_initial_step1(ires, NLoptID, real(NLOpt_InitialStep,DEVDP))
    else
        tmp_dx(:) = NLOpt_InitialStep * abs(tmp_ub(:)-tmp_lb(:))
        ! write(*,*) 'here ', tmp_dx
        call nlo_set_initial_step(ires, NLoptID, tmp_dx)
    end if

    istep = 0
    call nlo_set_min_objective(ires, NLoptID, opt_nlopt_fce, istep)
    if( ires .ne. NLOPT_SUCCESS ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to set nlo_set_min_objective!')
    end if

    tmp_xg(:) = FFParams(:)

    call nlo_optimize(ires, NLoptID, tmp_xg, final)

    if( istep .le. NOptSteps ) then
        write(DEV_OUT,*)
        call ffdev_utils_heading(DEV_OUT,'Final results', '-')
    else
        write(DEV_OUT,'(/,a)') ' >>> INFO: Maximum number of minimization steps was reached!'
        write(DEV_OUT,'(a,/)') ' >>> WARNING: Minimization was not completed!'
        call ffdev_utils_heading(DEV_OUT,'Intermediate results', '-')
    end if

    call write_header(.false.)
    call write_results(istep,FFError,0.0d0,0.0d0,.true.)

    write(DEV_OUT,*)
    select case(ires)
        case(NLOPT_SUCCESS)
            write(DEV_OUT,10) ires, 'NLOPT_SUCCESS'
        case(NLOPT_STOPVAL_REACHED)
            write(DEV_OUT,10) ires, 'NLOPT_STOPVAL_REACHED'
        case(NLOPT_FTOL_REACHED)
            write(DEV_OUT,10) ires, 'NLOPT_FTOL_REACHED'
        case(NLOPT_XTOL_REACHED)
            write(DEV_OUT,10) ires, 'NLOPT_XTOL_REACHED'
        case(NLOPT_MAXEVAL_REACHED)
            write(DEV_OUT,10) ires, 'NLOPT_MAXEVAL_REACHED'
        case(NLOPT_MAXTIME_REACHED)
            write(DEV_OUT,10) ires, 'NLOPT_MAXTIME_REACHED'
        case(NLOPT_FAILURE)
            write(DEV_OUT,10) ires, 'NLOPT_FAILURE'
        case(NLOPT_INVALID_ARGS)
            write(DEV_OUT,10) ires, 'NLOPT_INVALID_ARGS'
        case(NLOPT_OUT_OF_MEMORY)
            write(DEV_OUT,10) ires, 'NLOPT_OUT_OF_MEMORY'
        case(NLOPT_ROUNDOFF_LIMITED)
            write(DEV_OUT,10) ires, 'NLOPT_ROUNDOFF_LIMITED'
        case(NLOPT_FORCED_STOP)
            write(DEV_OUT,10) ires, 'NLOPT_FORCED_STOP'
    end select

    call nlo_destroy(NLoptID)

    deallocate(tmp_lb)
    deallocate(tmp_ub)
    deallocate(tmp_xg)
    deallocate(tmp_dx)

10 format('NLOpt finished with return status = ',I6,' ',A)

end subroutine opt_nlopt

!===============================================================================
! subroutine opt_nlopt_fce
! Evaluate the objective value for n trial parameters x and increment istep.
! Return the gradient in grad when need_gradient is positive.
!===============================================================================

subroutine opt_nlopt_fce(value, n, x, grad, need_gradient, istep)

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use ffdev_utils, only: ffdev_utils_exit

    use ffdev_ffopt_dat
    use ffdev_errors_dat
    use ffdev_parameters_dat
    use ffdev_parameters

    implicit none
    real(DEVDP)     :: value
    integer         :: n
    real(DEVDP)     :: x(n), grad(n)
    integer         :: need_gradient
    integer         :: istep
    ! --------------------------------------------
    real(DEVDP)     :: rmsg, maxgrad
    integer         :: ires
    ! --------------------------------------------------------------------------

    istep = istep + 1
    FFOptFceEvals = FFOptFceEvals + 1

    ! Reject invalid proposals before they reach geometry optimization.
    if( .not. all(ieee_is_finite(x)) ) then
        write(DEV_OUT,'(a,i0)') 'Nonfinite NLopt trial parameters at evaluation ',istep
        call ffdev_utils_exit(DEV_ERR,1,'Invalid trial parameters in opt_nlopt_fce!')
    end if
    FFParams(:) = x(:)

    if( need_gradient .gt. 0 ) then
        call ffdev_parameters_error(FFParams,FFError,FFParamsGrd)
        value = FFError
        grad(:) = FFParamsGrd(:)
    else
        FFParamsGrd(:) = 0.0d0
        if( (IntSamples .gt. 0) .and. (mod(istep,IntSamples) .eq. 0) ) then
            call ffdev_parameters_error_only(FFParams,FFError,.false.)
        else
            call ffdev_parameters_error_only(FFParams,FFError,.true.)
        end if
        value = FFError
    end if

    rmsg = ffdev_fopt_rmsg(FFParamsGrd,maxgrad)
    call write_results(istep,FFError,rmsg,maxgrad,.false.)

    if( IntSamples .gt. 0 ) then
        if( mod(istep,IntSamples) .eq. 0 ) then
            if( need_gradient > 0 ) then
                call ffdev_ffopt_intermediate_summary()
            else
                call ffdev_ffopt_summary_event(SMMLOG_INTERMEDIATE,FFError)
            end if
        end if
    end if

    if( istep .eq. NOptSteps ) then
        call nlo_force_stop(ires, NLoptID)
    end if

end subroutine opt_nlopt_fce

!===============================================================================
! subroutine opt_shark_nruns
!===============================================================================

subroutine opt_shark_nruns

    use ffdev_ffopt_dat
    use ffdev_utils
    use ffdev_errors_dat
    use ffdev_parameters_dat
    use ffdev_parameters
    use ffdev_targetset_dat
    use ffdev_topology

    implicit none
    integer     :: istep, i, k, alloc_status, bestid
    real(DEVDP) :: besterr, maxv, minv, rnd
    ! --------------------------------------------------------------------------

    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'Multiple-run SHARK', '+')

    ! allocate working array
    allocate(tmp_InitialParams(nactparms), &
             tmp_FinalParams(nactparms,Shark_NRuns), &
             tmp_FinalError(Shark_NRuns), stat=alloc_status)
    if( alloc_status .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate data for opt_shark_nruns!')
    end if

    ! save initial params
    tmp_InitialParams = FFParams
    besterr = 0.0d0
    do istep=1,Shark_NRuns

        CurrentProgRP = istep

        write(DEV_OUT,*)
        call ffdev_utils_heading(DEV_OUT,'+', '-')
        write(DEV_OUT,5) istep, Shark_NRuns
        call ffdev_utils_heading(DEV_OUT,'+', '-')

! initial guess
        select case(Shark_ParameterGuess)
            case(SHARK_GUESS_INPUT)
                FFParams = tmp_InitialParams
            case(SHARK_GUESS_KEEP)
                ! nothing to do
            case(SHARK_GUESS_RANDOMIZE)
                k = 1
                do i=1,nparams
                    if( .not. params(i)%enabled ) cycle
                    call random_number(rnd)
                    minv = ffdev_params_get_lower_bound_for_prms(i)
                    maxv = ffdev_params_get_upper_bound_for_prms(i)
                    FFParams(k) = minv + (maxv - minv)*rnd
                    k = k + 1
                end do
            case(SHARK_GUESS_RANDOMIZE_INPUT)
                k = 1
                do i=1,nparams
                    if( .not. params(i)%enabled ) cycle
                    call random_number(rnd)
                    minv = ffdev_params_get_lower_bound_for_prms(i)
                    maxv = ffdev_params_get_upper_bound_for_prms(i)
                    FFParams(k) = tmp_InitialParams(k) + (minv + (maxv - minv)*rnd)*Shark_InitialStep
                    k = k + 1
                end do
            case(SHARK_GUESS_MIX)
                if( istep .eq. 1 ) then
                    ! use input parameters
                    FFParams(:) = tmp_InitialParams(:)
                else if ( istep .eq. 2 ) then
                    ! damp with input
                    FFParams(:) = 0.5d0*(tmp_InitialParams(:) + tmp_FinalParams(:,1))
                else
                    ! use last two
                    FFParams(:) = 0.5d0*(tmp_FinalParams(:,istep-1) + tmp_FinalParams(:,istep-2))
                end if
            case default
                call ffdev_utils_exit(DEV_ERR,1,'Unsupported Shark_ParameterGuess in opt_shark_nruns!')
            end select

! print input parameters
        call ffdev_parameters_scatter(FFParams)
        call ffdev_parameters_print_parameters(PARAMS_SUMMARY_INITIAL)

! optimize
        write(DEV_OUT,*)
        call opt_shark

        ! save results
        tmp_FinalParams(:,istep) = FFParams(:)
        tmp_FinalError(istep)    = FFError

! print final parameters
        call ffdev_parameters_print_parameters(PARAMS_SUMMARY_OPTIMIZED)

        call ffdev_ffopt_summary_event(SMMLOG_FINAL,FFError)

        if( (istep .eq. 1) .or. (besterr .gt. FFError) ) then
            call ffdev_ffopt_summary_event(SMMLOG_BEST,FFError)
            besterr = FFError
        end if

        if( istep .ne. Shark_NRuns ) then
            write(DEV_OUT,*)
            call ffdev_utils_heading(DEV_OUT,'Next run', '#')
        end if
    end do

! print summary and select the best parameters

    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'Final summary', '+')
    write(DEV_OUT,*)
    write(DEV_OUT,10)
    write(DEV_OUT,20)

    bestid  = 1
    besterr = tmp_FinalError(bestid)

    do istep=1,Shark_NRuns
        write(DEV_OUT,30) istep,tmp_FinalError(istep)
        if( tmp_FinalError(istep) .lt. besterr ) then
            bestid = istep
            besterr = tmp_FinalError(istep)
        end if
    end do
    write(DEV_OUT,20)
    write(DEV_OUT,*)
    write(DEV_OUT,40) bestid,tmp_FinalError(bestid)

    call ffdev_parameters_print_statistics(tmp_FinalParams)

    select case(Shark_BestSolution)
        case(SHARK_BESTSOL_LOWEST)
            FFParams(:) = tmp_FinalParams(:,bestid)
            write(DEV_OUT,50) bestid
        case(SHARK_BESTSOL_MEAN)
            FFParams(:) = sum(tmp_FinalParams,dim=2)/Shark_NRuns
            write(DEV_OUT,60) Shark_NRuns
        case default
            call ffdev_utils_exit(DEV_ERR,1,'Unsupported Shark_BestSolution in opt_shark_nruns!')
    end select

    ! Evaluate the selected vector, including the objective at the parameter means.
    call ffdev_parameters_error_only(FFParams,FFError,.false.)

    call write_header(.false.)
    call write_results(0,FFError,0.0d0,0.0d0,.true.)

    deallocate(tmp_InitialParams,tmp_FinalParams,tmp_FinalError)

  5 format('# Shark run: ',I5,'/',I5)

 10 format('# Run          Error')
 20 format('# --- --------------')
 30 format(I5,1X,E14.6)
 40 format('Best run is ',I5,' with error ',E14.6)
 50 format('Final solution uses the lowest error from run ',I0,'.')
 60 format('Final solution uses the mean parameters from all ',I0,' runs.')

end subroutine opt_shark_nruns

!===============================================================================
! subroutine opt_shark
!===============================================================================

subroutine opt_shark

    use ffdev_ffopt_dat
    use ffdev_utils
    use ffdev_errors_dat
    use ffdev_parameters_dat
    use ffdev_parameters
    use ffdev_targetset_dat
    use ffdev_topology

    implicit none

    integer     :: istep, alloc_status
    real(DEVDP) :: error, lasterror
    integer     :: mineneattempts
    ! --------------------------------------------------------------------------

    mineneattempts = SHARK_MIN_ENE_TRESHOLD

    ! allocate working array
    allocate(tmp_lb(nactparms),tmp_ub(nactparms),tmp_xg(nactparms), stat=alloc_status)
    if( alloc_status .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate data for SHARK optimization!')
    end if

    call ffdev_params_get_lower_bounds(tmp_lb)
    call ffdev_params_get_upper_bounds(tmp_ub)

    if( Shark_EnableBoxing ) then
        call ffdev_ffopt_box_prms(FFParams,tmp_xg)
    else
        tmp_xg(:) = FFParams(:)
    end if

    call shark_create1(nactparms,Shark_Method,Shark_InitialStep,tmp_xg)

    ! Include properties requested for the initial summary.
    call ffdev_parameters_error_only(FFParams,FFError,.false.)

    istep = 0

    call write_header(.false.)
    call write_results(istep,FFError,0.0d0,0.0d0,.true.)

    call ffdev_ffopt_summary_event(SMMLOG_INITIAL,FFError)

    write(DEV_OUT,*)
    write(DEV_OUT,20)
    write(DEV_OUT,30)

    lasterror = 0.0d0

    do istep = 1, NOptSteps
        call shark_dostep1(error)

        if( ((OutSamples .gt. 0) .and. (mod(istep,OutSamples) .eq. 0)) .or. (istep .eq. 1) ) then
            write(DEV_OUT,40) istep,FFOptFceEvals,error
        end if

        call shark_getsol1(tmp_xg)

        if( Shark_EnableBoxing ) then
            call ffdev_ffopt_unbox_prms(tmp_xg,FFParams)
        else
            FFParams(:) = tmp_xg(:)
        end if

        if( IntSamples .gt. 0 ) then
            if( mod(istep,IntSamples) .eq. 0 ) then
                call ffdev_ffopt_intermediate_summary()
            end if
        end if
        if( istep .ne. 1 .and. abs(error - lasterror) .le. MinErrorChange ) then
            mineneattempts = mineneattempts - 1
        else
            mineneattempts = SHARK_MIN_ENE_TRESHOLD
        end if

        if( mineneattempts .eq. 0 ) then
            write(DEV_OUT,'(/,a,E16.10)') ' >>> INFO: Last error change     : ', abs(error - lasterror)
            write(DEV_OUT,'(a,E16.10)')   ' >>> INFO: Error change threshold : ', MinErrorChange
            write(DEV_OUT,'(a)') ' >>> INFO: Error change is below threshold! Minimization was stopped.'
            exit
        end if

        lasterror = error
    end do

    if( istep .le. NOptSteps ) then
        write(DEV_OUT,*)
        call ffdev_utils_heading(DEV_OUT,'Final results', '-')
    else
        write(DEV_OUT,'(/,a)') ' >>> INFO: Maximum number of minimization steps was reached!'
        write(DEV_OUT,'(a)') ' >>> WARNING: Minimization was not completed!'
        write(DEV_OUT,*)
        call ffdev_utils_heading(DEV_OUT,'Intermediate results', '-')
    end if

    ! this is required for multiple shark runs
    call ffdev_parameters_error_only(FFParams,FFError,.false.)
    call write_header(.true.)
    call write_results(istep,FFError,0.0d0,0.0d0,.true.)

    call shark_destroy1()

    deallocate(tmp_lb)
    deallocate(tmp_ub)
    deallocate(tmp_xg)

20 format('#     Step FceEvals          Error')
30 format('# -------- -------- --------------')
40 format(I10,1X,I8,1X,E14.6)

end subroutine opt_shark

!===============================================================================
! subroutine write_header
!===============================================================================

subroutine write_header(printmethod)

    use ffdev_ffopt_dat
    use ffdev_topology
    use ffdev_geometry
    use ffdev_errors

    implicit none
    logical     :: printmethod
    integer     :: major, minor, bugfix
    ! --------------------------------------------------------------------------

    if( printmethod ) then
        select case(OptimizationMethod)
            case(MINIMIZATION_SINGLE_POINT)
                write(DEV_OUT,5)
            case(MINIMIZATION_STEEPEST_DESCENT)
                write(DEV_OUT,10)
            case(MINIMIZATION_LBFGS)
                write(DEV_OUT,15)
            case(MINIMIZATION_NLOPT)
                call nloptv(major, minor, bugfix)
                write(DEV_OUT,17) major, minor, bugfix
            case(MINIMIZATION_SHARK)
                write(DEV_OUT,18)
        end select
    end if

! scaling weighting factors

    write(DEV_OUT,*)
    write(DEV_OUT,25,ADVANCE='NO')
    call ffdev_errors_ffopt_header_II
    write(DEV_OUT,*)

    write(DEV_OUT,30,ADVANCE='NO')
    call ffdev_errors_ffopt_header_scale_fac
    write(DEV_OUT,*)

    write(DEV_OUT,32,ADVANCE='NO')
    call ffdev_errors_ffopt_header_weight
    write(DEV_OUT,*)

    write(DEV_OUT,34,ADVANCE='NO')
    call ffdev_errors_ffopt_header_emode
    write(DEV_OUT,*)

    write(DEV_OUT,25,ADVANCE='NO')
    call ffdev_errors_ffopt_header_II
    write(DEV_OUT,*)

! error domains
    write(DEV_OUT,20,ADVANCE='NO')
    call ffdev_errors_ffopt_header_I

    select case(OptimizationMethod)
        case(MINIMIZATION_LBFGS,MINIMIZATION_STEEPEST_DESCENT)
            write(DEV_OUT,60)
        case(MINIMIZATION_NLOPT,MINIMIZATION_SHARK,MINIMIZATION_SINGLE_POINT)
            write(DEV_OUT,*)
    end select

    write(DEV_OUT,25,ADVANCE='NO')
    call ffdev_errors_ffopt_header_II

    select case(OptimizationMethod)
        case(MINIMIZATION_LBFGS,MINIMIZATION_STEEPEST_DESCENT)
            write(DEV_OUT,65)
        case(MINIMIZATION_NLOPT,MINIMIZATION_SHARK,MINIMIZATION_SINGLE_POINT)
            write(DEV_OUT,*)
    end select

  5 format('# Mode = Single Point')
 10 format('# Mode = Steepest Descent')
 15 format('# Mode = L-BFGS')
 17 format('# Mode = NLOPT v',I1,'.',I1,'.',I1)
 18 format('# Mode = Shark-ML')

 20 format('# STEP        Error')
 25 format('#----- ------------')

 30 format('# Scale factor     ')
 32 format('# Weight           ')
 34 format('# Mode             ')

 60 format('         RMSG         maxG')
 65 format(' ------------ ------------')

end subroutine write_header

!===============================================================================
! subroutine write_results
!===============================================================================

subroutine write_results(istep,errfcetot,rmsg,maxgrad,done)

    use ffdev_ffopt_dat
    use ffdev_errors_dat
    use ffdev_errors

    implicit none
    integer             :: istep
    real(DEVDP)         :: errfcetot
    real(DEVDP)         :: rmsg
    real(DEVDP)         :: maxgrad
    logical             :: done
    logical             :: ldone
    ! -----------------------------------------------------------------------------

    ldone = done
    if( OutSamples .gt. 0 ) then
        ldone = ldone .or. (mod(istep,OutSamples) .eq. 0)
    end if
    ldone = ldone .or. (istep .eq. 1)

    ! write energies
    if( ldone) then
        write(DEV_OUT,10,ADVANCE='NO') istep, errfcetot

        call ffdev_errors_ffopt_results()

        select case(OptimizationMethod)
            case(MINIMIZATION_LBFGS,MINIMIZATION_STEEPEST_DESCENT)
                write(DEV_OUT,20) rmsg,maxgrad
            case(MINIMIZATION_NLOPT,MINIMIZATION_SHARK,MINIMIZATION_SINGLE_POINT)
                write(DEV_OUT,*)
        end select
        flush(DEV_OUT)
    end if

 10 format(I6,1X,E12.5)
 20 format(1X,E12.5,1X,E12.5)

end subroutine write_results

! ==============================================================================
! function ffdev_gradient_rmsg
! ==============================================================================

real(DEVDP) function ffdev_fopt_rmsg(grd,maxgrad)

    use ffdev_parameters_dat

    implicit none
    real(DEVDP)     :: grd(:)
    real(DEVDP)     :: maxgrad
    ! ------------------------------
    integer         :: i
    real(DEVDP)     :: norm
    !------------------------------------------------------------------------------

    maxgrad = 0.0
    ffdev_fopt_rmsg = 0.0

    if( nactparms .eq. 0 ) return

    do i=1,nactparms
        norm = grd(i)**2
        if( abs(grd(i)) > abs(maxgrad) ) then
            maxgrad = grd(i)
        end if
        ffdev_fopt_rmsg = ffdev_fopt_rmsg + norm
    end do

    ffdev_fopt_rmsg = sqrt(ffdev_fopt_rmsg/real(nactparms))

    return

end function ffdev_fopt_rmsg

! ==============================================================================
! subroutine ffdev_ffopt_print_prms_grad
! ==============================================================================

subroutine ffdev_ffopt_print_prms_grad()

    use ffdev_parameters_dat
    use ffdev_ffopt_dat

    implicit none
    integer         :: i
    ! --------------------------------------------------------------------------

    write(DEV_OUT,*)
    write(DEV_OUT,10)
    write(DEV_OUT,20)

    do i=1,nactparms
        write(DEV_OUT,30) i, FFParams(i), FFParamsGrd(i)
    end do

 10 format('# Indx        Value       Grad')
 20 format('# ---- ------------ ------------')
 30 format(I6,1X,E12.6,1X,E12.6)

end subroutine ffdev_ffopt_print_prms_grad

! ==============================================================================
! subroutine ffdev_ffopt_unbox_prms
! ==============================================================================

subroutine ffdev_ffopt_unbox_prms(boxed,prms)

    use ffdev_parameters_dat
    use ffdev_ffopt_dat

    implicit none
    real(DEVDP)     :: boxed(:)
    real(DEVDP)     :: prms(:)
    ! --------------------------------------------
    integer         :: i, j
    ! --------------------------------------------------------------------------

    i = 1
    do j=1,nparams
        if( .not. params(j)%enabled ) cycle
        if( (params(j)%realm .eq. REALM_DIH_G) .or. (params(j)%realm .eq. REALM_IMPR_G) ) then
            prms(i) = boxed(i)
        else
            prms(i) = tmp_lb(i) + 0.5d0*(tmp_ub(i)-tmp_lb(i))*(1.0d0-cos(boxed(i)))
        end if
        i = i + 1
    end do

end subroutine ffdev_ffopt_unbox_prms

! ==============================================================================
! subroutine ffdev_ffopt_box_prms
! ==============================================================================

subroutine ffdev_ffopt_box_prms(prms,boxed)

    use ffdev_parameters_dat
    use ffdev_ffopt_dat

    implicit none
    real(DEVDP)     :: prms(:)
    real(DEVDP)     :: boxed(:)
    ! --------------------------------------------
    integer         :: i, j
    real(DEVDP)     :: sc
    ! --------------------------------------------------------------------------

    i = 1
    do j=1,nparams
        if( .not. params(j)%enabled ) cycle
        if( (params(j)%realm .eq. REALM_DIH_G) .or. (params(j)%realm .eq. REALM_IMPR_G) ) then
            boxed(i) = prms(i)
        else
            sc = 1.0d0 - 2.0d0*(prms(i)-tmp_lb(i))/(tmp_ub(i)-tmp_lb(i))
            if( sc .gt.  1.0d0 ) sc =  1.0d0
            if( sc .lt. -1.0d0 ) sc = -1.0d0
            boxed(i) = acos(sc)
        end if
        i = i + 1
    end do

end subroutine ffdev_ffopt_box_prms

!===============================================================================
!-------------------------------------------------------------------------------
!===============================================================================

end module ffdev_ffopt

!-------------------------------------------------------------------------------
! this must be outside of fortran module because
! the procedure is called from c++ interface
!-------------------------------------------------------------------------------

!===============================================================================
! subroutine opt_shark_fce1
!===============================================================================

subroutine opt_shark_fce1(n, x, value)

    use ffdev_ffopt_dat
    use ffdev_errors_dat
    use ffdev_parameters_dat
    use ffdev_parameters
    use ffdev_ffopt

    implicit none
    integer         :: n
    real(DEVDP)     :: x(n)
    real(DEVDP)     :: value
    ! --------------------------------------------------------------------------

    FFOptFceEvals = FFOptFceEvals + 1

    if( Shark_EnableBoxing ) then
        call ffdev_ffopt_unbox_prms(x,FFParams)
    else
        FFParams(:) = x(:)
    end if
    call ffdev_parameters_error_only(FFParams,FFError,.true.)

    value = FFError

end subroutine opt_shark_fce1

!===============================================================================
!-------------------------------------------------------------------------------
!===============================================================================



