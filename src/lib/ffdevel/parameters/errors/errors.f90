! ==============================================================================
! This file is part of FFDevel.
!    Copyright (C) 2026 Petr Kulhanek, kulhanek@chemi.muni.cz
!    Copyright (C) 2018 Petr Kulhanek, kulhanek@chemi.muni.cz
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

module ffdev_errors

use ffdev_errors_dat
use ffdev_constants
use ffdev_variables

contains

! ==============================================================================
! subroutine ffdev_errors_init
! ==============================================================================

subroutine ffdev_errors_init()

    use ffdev_errors_dat

    implicit none
    integer             :: i
    ! --------------------------------------------------------------------------

    ! clear what should be calculated
    errors_calc_ene     = .false.
    errors_calc_grad    = .false.
    errors_calc_hess    = .false.
    errors_calc_ihess   = .false.

    ! init all error
    do i=1,NumOfErrorFces
        call ErrorFceList(i)%ErrFce%init_errfce()
    end do

end subroutine ffdev_errors_init

! ==============================================================================
! subroutine ffdev_errors_error_setup_domains
! opt_only skips properties and penalties needed only for summaries.
! ==============================================================================

subroutine ffdev_errors_error_setup_domains(opt_only)

    use ffdev_errors_dat

    implicit none
    logical,intent(in)  :: opt_only
    ! --------------------------------------------
    integer         :: i
    ! --------------------------------------------------------------------------

    ! clear what should be calculated
    errors_calc_ene     = .false.
    errors_calc_grad    = .false.
    errors_calc_hess    = .false.
    errors_calc_ihess   = .false.

    ! setup domains
    do i=1,NumOfErrorFces
        associate(err => ErrorFceList(i)%ErrFce)
            if( err%is_required(opt_only) ) call err%setup_domains_errfce()
        end associate
    end do

end subroutine ffdev_errors_error_setup_domains

! ==============================================================================
! subroutine ffdev_errors_error_only
! opt_only skips properties and penalties needed only for summaries.
! ==============================================================================

subroutine ffdev_errors_error_only(errfcetot,opt_only)

    use ffdev_errors_dat
    use ffdev_timers

    implicit none
    real(DEVDP)     :: errfcetot
    logical,intent(in)  :: opt_only
    ! --------------------------------------------
    integer         :: i
    ! --------------------------------------------------------------------------

    call ffdev_timers_start_timer(FFDEV_ERRORS_TIMER)

    errfcetot = 0.0d0

    ! get individual errors
    do i=1,NumOfErrorFces
        associate(err => ErrorFceList(i)%ErrFce)
            err%RepValue = 0.0d0
            if( .not. err%is_required(opt_only) ) cycle
            call err%calc_errfce()

            ! Summary-only penalties never contribute to the objective.
            if( .not. err%Enabled ) cycle
            if( err%ScaleFac .le. 0.0d0 ) cycle
            select case(err%ErrorMode)
                case(EM_WE2IS2)
                    errfcetot = errfcetot + err%Weight * err%RepValue**2 / err%ScaleFac**2
                case(EM_WEIS)
                    errfcetot = errfcetot + err%Weight * err%RepValue / err%ScaleFac
            end select
        end associate
    end do

    call ffdev_timers_stop_timer(FFDEV_ERRORS_TIMER)

end subroutine ffdev_errors_error_only

!===============================================================================
! subroutine ffdev_errors_ffopt_header_I
!===============================================================================

subroutine ffdev_errors_ffopt_header_I()

    use ffdev_errors_dat

    implicit none
    integer             :: i
    ! --------------------------------------------------------------------------

    ! get individual errors
    do i=1,NumOfErrorFces
        write(DEV_OUT,10,ADVANCE='NO') trim(ErrorFceList(i)%ErrFce%Title)
        associate(err => ErrorFceList(i)%ErrFce)
            if( err%Enabled .and. err%Section == 'siareg' ) write(DEV_OUT,10,ADVANCE='NO') 'SIAReg(w)'
        end associate
    end do

 10 format(1X,A12)

end subroutine ffdev_errors_ffopt_header_I

!===============================================================================
! subroutine ffdev_errors_ffopt_header_II
!===============================================================================

subroutine ffdev_errors_ffopt_header_II()

    use ffdev_errors_dat

    implicit none
    integer             :: i
    ! --------------------------------------------------------------------------

    do i=1,NumOfErrorFces
        write(DEV_OUT,10,ADVANCE='NO')
        associate(err => ErrorFceList(i)%ErrFce)
            if( err%Enabled .and. err%Section == 'siareg' ) write(DEV_OUT,10,ADVANCE='NO')
        end associate
    end do

 10 format(' ------------')

end subroutine ffdev_errors_ffopt_header_II

!===============================================================================
! subroutine ffdev_errors_ffopt_header_scale_fac
!===============================================================================

subroutine ffdev_errors_ffopt_header_scale_fac()

    use ffdev_errors_dat

    implicit none
    integer             :: i
    ! --------------------------------------------------------------------------

    do i=1,NumOfErrorFces
        write(DEV_OUT,10,ADVANCE='NO') ErrorFceList(i)%ErrFce%ScaleFac
        associate(err => ErrorFceList(i)%ErrFce)
            if( err%Enabled .and. err%Section == 'siareg' ) write(DEV_OUT,'(13x)',advance='no')
        end associate
    end do

10 format(1X,E12.5)

end subroutine ffdev_errors_ffopt_header_scale_fac

!===============================================================================
! subroutine ffdev_errors_ffopt_header_weight
!===============================================================================

subroutine ffdev_errors_ffopt_header_weight()

    use ffdev_errors_dat

    implicit none
    integer             :: i
    ! --------------------------------------------------------------------------

    do i=1,NumOfErrorFces
        write(DEV_OUT,10,ADVANCE='NO') ErrorFceList(i)%ErrFce%Weight
        associate(err => ErrorFceList(i)%ErrFce)
            if( err%Enabled .and. err%Section == 'siareg' ) write(DEV_OUT,'(13x)',advance='no')
        end associate
    end do

10 format(1X,E12.5)

end subroutine ffdev_errors_ffopt_header_weight

!===============================================================================
! subroutine ffdev_errors_ffopt_header_emode
!===============================================================================

subroutine ffdev_errors_ffopt_header_emode()

    use ffdev_errors_dat

    implicit none
    integer             :: i
    ! --------------------------------------------------------------------------

    do i=1,NumOfErrorFces
        select case(ErrorFceList(i)%ErrFce%ErrorMode)
            case(EM_WE2IS2)
                write(DEV_OUT,10,ADVANCE='NO') 'w*e^2/s^2'
            case(EM_WEIS)
                write(DEV_OUT,10,ADVANCE='NO') 'w*e/s'
        end select
        associate(err => ErrorFceList(i)%ErrFce)
            if( err%Enabled .and. err%Section == 'siareg' ) write(DEV_OUT,10,ADVANCE='NO') 'weighted'
        end associate
    end do

10 format(1X,A12)

end subroutine ffdev_errors_ffopt_header_emode

!===============================================================================
! subroutine ffdev_errors_ffopt_results
!===============================================================================

subroutine ffdev_errors_ffopt_results()

    use ffdev_errors_dat

    implicit none
    integer             :: i
    ! --------------------------------------------------------------------------

    do i=1,NumOfErrorFces
        write(DEV_OUT,10,ADVANCE='NO') ErrorFceList(i)%ErrFce%RepValue
        associate(err => ErrorFceList(i)%ErrFce)
            if( err%Enabled .and. err%Section == 'siareg' ) write(DEV_OUT,10,ADVANCE='NO') err%Weight*err%RepValue/err%ScaleFac
        end associate
    end do

10 format(1X,E12.5)

end subroutine ffdev_errors_ffopt_results

! ==============================================================================
! ==============================================================================
! subroutine ffdev_errors_sia_regularization
!
! Report the effect of regularization along the data's right singular vectors.
! For a displacement t*v (t positive), separate the nonsmooth |t| coefficient
! at zero from the smooth quadratic coefficient (half directional curvature).
! ids - parameter indices in sensitivity matrix column order
! fit - combined data spectrum and right singular vectors
! ==============================================================================

subroutine ffdev_errors_sia_regularization(ids,fit)
    use ffdev_parameters_dat, only: params,nparams
    use ffdev_sia_dat, only: SIA_SPECTRUM
    implicit none
    integer,intent(in) :: ids(:)
    type(SIA_SPECTRUM),intent(in) :: fit
    ! -------------------------------------------
    real(DEVDP) :: kink(size(ids)),quad(size(ids)),coef
    integer :: i,j,k,root,col(nparams),zeros
    ! --------------------------------------------------------------------------

    ! Tied parameters move with their independent root.
    col = 0
    do j=1,size(ids)
        col(ids(j)) = j
    end do
    do i=1,nparams
        if( params(i)%identity == 0 ) cycle
        root = params(i)%identity
        do while( params(root)%identity > 0 )
            root = params(root)%identity
        end do
        col(i) = col(root)
    end do

    do k=1,NumOfErrorFces
        select type(reg => ErrorFceList(k)%ErrFce)
        class is(RegularizationType)
            if( reg%Section == 'siareg' ) cycle
            if( .not. reg%Enabled .or. reg%Weight <= 0.0d0 ) cycle
            kink = 0.0d0
            quad = 0.0d0
            zeros = 0
            if( reg%TermCount == 0 ) cycle
            do i=1,nparams
                if( params(i)%realm /= reg%Realm .or. col(i) == 0 ) cycle

                ! Symmetric steps cancel linear terms away from the L1 cusp.
                associate(direction => fit%vt(:,col(i)))
                    if( reg%Order == 2 ) then
                        quad = quad + direction**2
                    else if( params(i)%value == 0.0d0 ) then
                        zeros = zeros + 1
                        kink = kink + abs(direction)
                    end if
                end associate
            end do

            ! Apply the same weighted mean as the regularization objective.
            coef = reg%Weight / reg%ScaleFac / real(reg%TermCount,DEVDP)
            quad = coef * quad
            kink = coef * kink
            write(DEV_OUT,'(/,2a)') '# Separate regularization effect along combined data modes: ',trim(reg%Title)
            if( reg%Order == 1 ) write(DEV_OUT,'(a,i0)') '# Active or tied L1 terms at zero = ',zeros
            write(DEV_OUT,'(a)') '# Mode     Data sigma^2     Reg |step|       Reg step^2  (symmetric local change)'
            do j=1,size(ids)
                write(DEV_OUT,'(i6,3es17.7)') j,fit%sigma(j)**2,kink(j),quad(j)
            end do
        end select
    end do
end subroutine ffdev_errors_sia_regularization

! ==============================================================================
logical function ffdev_errors_sia_requested()

    implicit none
    integer :: k

    ffdev_errors_sia_requested = .false.
    do k=1,NumOfErrorFces
        if( .not. ErrorFceList(k)%ErrFce%SIA ) cycle
        ffdev_errors_sia_requested = .true.
        return
    end do

end function ffdev_errors_sia_requested

! ==============================================================================
! ffdev_errors_sia_collect reports physical blocks and returns nb normalized
! blocks with objective coefficients. Missing sources are listed in failed.
! ==============================================================================
subroutine ffdev_errors_sia_collect(blocks,nb,failed)

    use ffdev_sia_dat, only: sia_cache
    use ffdev_targetset_dat, only: nsets

    implicit none
    type(SIA_BLOCK),allocatable,intent(out) :: blocks(:)
    integer,intent(out)                     :: nb
    character(*),intent(out)                :: failed(:)
    ! -------------------------------------------
    integer                                 :: k
    real(DEVDP)                             :: scale,weight
    ! --------------------------------------------------------------------------

    ! Collect only enabled physical penalties that produced SIA rows.
    allocate(blocks(NumOfErrorFces),sia_cache(nsets))
    failed = ''
    nb = 0
    do k=1,NumOfErrorFces
        associate(err => ErrorFceList(k)%ErrFce)
            err%SIAInfo = SIA_BLOCK()
            if( .not. err%SIA ) cycle
            call err%print_sia_summary_errfce()
            if( .not. allocated(err%SIAInfo%rows) ) then
                ! Non-SIA penalties can also accept the generic sia keyword.
                if( err%Enabled .and. index(' '//SIA_SOURCES//' ',' '//trim(err%Section)//' ') > 0 ) failed(k) = err%Section
                cycle
            end if
            call move_alloc(err%SIAInfo%rows,blocks(nb+1)%rows)
            call move_alloc(err%SIAInfo%ids,blocks(nb+1)%ids)
            if( .not. err%Enabled .or. err%Weight == 0.0d0 ) cycle
            scale = err%ScaleFac
            if( scale <= 0.0d0 .or. err%Weight < 0.0d0 ) then
                write(DEV_OUT,'(2a)') '# Combined SIA skips nonpositive scale or negative weight for ',trim(err%SIAInfo%name)
                cycle
            end if
            select case(err%ErrorMode)
                case(EM_WE2IS2)
                    weight = err%Weight/scale**2
                case(EM_WEIS)
                    ! Match the first derivative of w*||r||/s with a local
                    ! weighted squared norm. There is no finite weight at zero.
                    if( err%RepValue <= 0.0d0 ) then
                        write(DEV_OUT,'(2a)') '# Combined SIA skips zero linear RMSE for ',trim(err%SIAInfo%name)
                        cycle
                    end if
                    weight = err%Weight/(2*scale*err%RepValue)
                case default
                    cycle
            end select
            nb = nb+1
            call move_alloc(err%SIAInfo%labels,blocks(nb)%labels)
            blocks(nb)%source = err%Section
            blocks(nb)%relaxed = err%SIAInfo%relaxed
            call move_alloc(err%SIAInfo%mask,blocks(nb)%mask)
            blocks(nb)%name = err%SIAInfo%name
            blocks(nb)%nobs = err%SIAInfo%nobs
            blocks(nb)%numerical = err%SIAInfo%numerical
            blocks(nb)%rows = blocks(nb)%rows/sqrt(err%SIAInfo%normalizer)
            blocks(nb)%weight = weight
        end associate
    end do
    deallocate(sia_cache)
end subroutine ffdev_errors_sia_collect

! ==============================================================================
! subroutine ffdev_errors_summary
! ==============================================================================

subroutine ffdev_errors_summary(logmode)

    use ffdev_errors_dat
    use ffdev_targetset_dat
    use ffdev_utils

    implicit none
    integer     :: logmode
    ! --------------------------------------------
    logical     :: printflag, printsum
    integer     :: i,j,k
    ! --------------------------------------------------------------------------

    printflag = .false.
    do k=1,NumOfErrorFces
        printflag = printflag .or. ErrorFceList(k)%ErrFce%PrintSummary
    end do

    if( .not. printflag ) then
        ! no error to report
        return
    end if

    write(DEV_OUT,*)
    write(DEV_OUT,1)
    select case(logmode)
        case(SMMLOG_INITIAL)
            call ffdev_utils_heading(DEV_OUT,'Initial Error Statistics',':')
        case(SMMLOG_INTERMEDIATE)
            call ffdev_utils_heading(DEV_OUT,'Intermediate Error Statistics',':')
        case(SMMLOG_FINAL)
            call ffdev_utils_heading(DEV_OUT,'Final Error Statistics',':')
    end select
    write(DEV_OUT,1)

    do k=1,NumOfErrorFces
        call ErrorFceList(k)%ErrFce%print_individual_summary_errfce()
    end do

    ! summary per sets
    printflag = .false.
    do i=1,nsets
        do k=1,NumOfErrorFces
            if( .not. ErrorFceList(k)%ErrFce%is_set_selected(i) ) cycle
            printsum = .false.
            call ErrorFceList(k)%ErrFce%print_set_summary_errfce(i,printsum)
            printflag = printflag .or. printsum
        end do
    end do

    if( printflag ) then
        write(DEV_OUT,*)
        write(DEV_OUT,10)

        do i=1,nsets
            do k=1,NumOfErrorFces
                if( .not. ErrorFceList(k)%ErrFce%is_set_selected(i) ) cycle
                printsum = .false.
                call ErrorFceList(k)%ErrFce%print_set_summary_errfce(i,printsum)
                if( .not. printsum ) cycle

                write(DEV_OUT,*)
                write(DEV_OUT,5) i
                printsum = .true.
                call ErrorFceList(k)%ErrFce%print_set_summary_errfce(i,printsum)
            end do
        end do
    end if

    ! summary per points
    printflag = .false.
    do i=1,nsets
        do j=1,sets(i)%ngeos
            do k=1,NumOfErrorFces
                if( ErrorFceList(k)%ErrFce%get_pts_weight(i,j) == 0.0d0 ) cycle
                printsum = .false.
                call ErrorFceList(k)%ErrFce%print_pts_summary_errfce(sets(i)%top,sets(i)%geo(j),printsum)
                printflag = printflag .or. printsum
            end do
        end do
    end do ! <- do we need to print anything?

    if( printflag ) then
        write(DEV_OUT,*)
        write(DEV_OUT,20)

        do i=1,nsets
            do j=1,sets(i)%ngeos

                printflag = .false.
                do k=1,NumOfErrorFces
                    if( ErrorFceList(k)%ErrFce%get_pts_weight(i,j) == 0.0d0 ) cycle
                    printsum = .false.
                    call ErrorFceList(k)%ErrFce%print_pts_summary_errfce(sets(i)%top,sets(i)%geo(j),printsum)
                    printflag = printflag .or. printsum
                end do  ! <- do we need to print something for the PTS?

                if( .not. printflag ) cycle

                write(DEV_OUT,*)
                write(DEV_OUT,6) i,j

                do k=1,NumOfErrorFces
                    associate(item => ErrorFceList(k)%ErrFce)
                        item%SummaryWeight = item%get_pts_weight(i,j)
                        if( item%SummaryWeight == 0.0d0 ) cycle
                        printsum = .true.
                        call item%print_pts_summary_errfce(sets(i)%top,sets(i)%geo(j),printsum)
                    end associate
                end do
                ! Both ihess realms share the diagonals only for this point.
                if( allocated(sets(i)%geo(j)%ihess_parts) ) deallocate(sets(i)%geo(j)%ihess_parts)
            end do
        end do
        do k=1,NumOfErrorFces
            call ErrorFceList(k)%ErrFce%finish_pts_summary()
        end do
    end if

 1 format('# ==============================================================================')
 5 format('== [SET] #',I2.2,' ===================================================================')
 6 format('== [SET#',I5.5,']/[GEO#',I6.6,'] ====================================================')
10 format('== # SUMMARY PER SETS #')
20 format('== # SUMMARY PER POINTS #')

end subroutine ffdev_errors_summary

! ------------------------------------------------------------------------------

end module ffdev_errors
