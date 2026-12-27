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

module ffdev_errors_dat

use ffdev_sia_dat, only: SIA_BLOCK
use ffdev_constants
use ffdev_variables

! ------------------------------------------------------------------------------

integer,parameter       :: EE_ABS       = 1 ! absolute
integer,parameter       :: EE_REL       = 2 ! relative
integer,parameter       :: EE_LOG       = 3 ! log

! ------------------------------------------------------------------------------

integer,parameter       :: EM_WE2IS2    = 1 ! w * e^2 / s^2
integer,parameter       :: EM_WEIS      = 2 ! w * e / s

! base class for error function ------------------------------------------------
type ErrorFceType
    ! setup
    logical                     :: Enabled      ! enable the error as the part of the optimized objective function
    logical                     :: PrintSummary ! print error summary
    logical                     :: SIA          ! Sensitivity and Identifiability Analysis
    logical                     :: PrintSIAMatrix = .false.  ! print sensitivity matrix rows
    logical                     :: OnlyFFOpt    ! consider items that are related to optimized parameters
    real(DEVDP)                 :: ScaleFac     ! scale factor
    real(DEVDP)                 :: Weight       ! weight of error function
    logical,allocatable         :: SetMask(:)   ! global target set indices, unallocated selects all

    ! calculated
    type(SIA_BLOCK)             :: SIAInfo      ! compact sensitivity rows for the current summary
    character(MAX_TITLE)        :: Title        ! short description

    ! values
    integer                     :: ErrorMode    ! w * e^2 / s^2 | w * e / s
    real(DEVDP)                 :: ScaleFacUsed
    real(DEVDP)                 :: RepValue     ! reported value of error function - no scaling, no weighting

    contains
        ! executive methods
        procedure               :: init_errfce
        procedure               :: load_errfce
        procedure               :: set_title_errfce
        procedure               :: is_set_selected
        procedure               :: is_required
        procedure               :: setup_domains_errfce
        procedure               :: calc_errfce
        procedure               :: print_individual_summary_errfce
        procedure               :: print_set_summary_errfce
        procedure               :: print_pts_summary_errfce
        procedure               :: print_sia_summary_errfce
end type ErrorFceType

! ------------------------------------------------------------------------------

type,extends(ErrorFceType) :: RegularizationType
    integer :: Realm
    integer :: Order
end type RegularizationType

type ErrorFcePointer
    class(ErrorFceType),pointer   :: ErrFce
end type ErrorFcePointer

! ------------------------------------------------------------------------------

integer                             :: NumOfErrorFces = 0   ! number of error functions
type(ErrorFcePointer),allocatable   :: ErrorFceList(:)      ! list of error functions

! ------------------------------------------------------------------------------

real(DEVDP)             :: FFError

! ------------------------------------------------------------------------------

integer, parameter      :: SMMLOG_INITIAL       = 1
integer, parameter      :: SMMLOG_INTERMEDIATE  = 2
integer, parameter      :: SMMLOG_FINAL         = 3
integer, parameter      :: SMMLOG_BEST          = 4

! ------------------------------------------------------------------------------
! internal setup
logical                 :: errors_calc_ene      = .false.
logical                 :: errors_calc_grad     = .false.
logical                 :: errors_calc_hess     = .false.
logical                 :: errors_calc_ihess    = .false.

contains
!===============================================================================
! Subroutine:  init_errfce
!===============================================================================

subroutine init_errfce(err_item)

    implicit none
    class(ErrorFceType)    :: err_item
    ! --------------------------------------------------------------------------

    if( allocated(err_item%SetMask) ) deallocate(err_item%SetMask)
    err_item%Title          = ''

    err_item%Enabled        = .false.
    err_item%PrintSummary   = .false.
    err_item%SIA            = .false.
    err_item%PrintSIAMatrix = .false.
    err_item%OnlyFFOpt      = .false.
    err_item%ScaleFac       = 1.0d0
    err_item%Weight         = 1.0d0

    err_item%ErrorMode      = EM_WEIS
    err_item%ScaleFacUsed   = 0.0d0
    err_item%RepValue       = 0.0d0

end subroutine init_errfce

!===============================================================================
! function is_set_selected
!
! Return whether the penalty err_item includes global target set index iset.
!===============================================================================

logical function is_set_selected(err_item,iset)

    implicit none
    class(ErrorFceType),intent(in) :: err_item
    integer,intent(in)             :: iset
    ! --------------------------------------------------------------------------

    is_set_selected = .true.
    if( allocated(err_item%SetMask) ) is_set_selected = err_item%SetMask(iset)

end function is_set_selected

!===============================================================================
! Subroutine:  load_errfce
!
! Read common penalty settings for err_item from the current section of fin.
!===============================================================================

subroutine load_errfce(err_item,fin)

    use ffdev_targetset_dat, only: sets,nsets
    use prmfile
    use ffdev_utils

    implicit none
    class(ErrorFceType) :: err_item
    type(PRMFILE_TYPE)  :: fin
    ! --------------------------------------------
    character(MAX_TITLE)        :: mode
    character(PRMFILE_MAX_PATH) :: field
    integer                     :: i,iset
    ! --------------------------------------------------------------------------

    ! load setup
    if( prmfile_get_logical_by_key(fin,'enabled', err_item%Enabled)) then
        write(DEV_OUT,110) prmfile_onoff(err_item%Enabled)
    else
        write(DEV_OUT,115) prmfile_onoff(err_item%Enabled)
    end if
    if( prmfile_get_logical_by_key(fin,'summary', err_item%PrintSummary)) then
        write(DEV_OUT,130) prmfile_onoff(err_item%PrintSummary)
    else
        write(DEV_OUT,135) prmfile_onoff(err_item%PrintSummary)
    end if
    if( prmfile_get_logical_by_key(fin,'sia', err_item%SIA)) then
        write(DEV_OUT,180) prmfile_onoff(err_item%SIA)
    else
        write(DEV_OUT,185) prmfile_onoff(err_item%SIA)
    end if
    if( prmfile_get_logical_by_key(fin,'sia_matrix', err_item%PrintSIAMatrix)) then
        write(DEV_OUT,190) prmfile_onoff(err_item%PrintSIAMatrix)
    else
        write(DEV_OUT,195) prmfile_onoff(err_item%PrintSIAMatrix)
    end if
    if( prmfile_get_real8_by_key(fin,'scale_fac', err_item%ScaleFac)) then
        write(DEV_OUT,150) err_item%ScaleFac
    else
        write(DEV_OUT,155) err_item%ScaleFac
    end if
    if( prmfile_get_real8_by_key(fin,'weight', err_item%Weight)) then
        write(DEV_OUT,120) err_item%Weight
    else
        write(DEV_OUT,125) err_item%Weight
    end if

    select case(err_item%ErrorMode)
        case(EM_WE2IS2)
            mode = 'we2is2'
        case(EM_WEIS)
            mode = 'weis'
    end select

    if( prmfile_get_string_by_key(fin,'mode', mode)) then
        write(DEV_OUT,160) mode
    else
        write(DEV_OUT,165) mode
    end if

    select case(trim(mode))
        case('we2is2')
            err_item%ErrorMode = EM_WE2IS2
        case('weis')
            err_item%ErrorMode = EM_WEIS
        case default
            call ffdev_utils_exit(DEV_ERR,1,'Not implemented in error mode '''//trim(mode)//''' in load_errfce!')
    end select


    if( prmfile_get_logical_by_key(fin,'onlyffopt', err_item%OnlyFFOpt)) then
        write(DEV_OUT,140) prmfile_onoff(err_item%OnlyFFOpt)
    else
        write(DEV_OUT,145) prmfile_onoff(err_item%OnlyFFOpt)
    end if

    ! Resolve target names once, retaining global indices for references and SIA.
    if( allocated(err_item%SetMask) ) deallocate(err_item%SetMask)
    if( prmfile_init_field_by_key(fin,'sets') ) then
        select type(err_item)
            class is(RegularizationType)
                call ffdev_utils_exit(DEV_ERR,1,'The sets keyword is not supported for regularization!')
        end select

        ! A bare key can leave the field reader positioned on its last character.
        if( len_trim(fin%CurrentLine%Text) .le. len('sets') ) then
            call ffdev_utils_exit(DEV_ERR,1,'The sets keyword requires target set names!')
        end if
        allocate(err_item%SetMask(nsets))
        err_item%SetMask = .false.
        do while( prmfile_get_field_by_key(fin,field) )
            iset = 0
            do i=1,nsets
                if( len_trim(sets(i)%name) .eq. 0 ) cycle
                if( trim(sets(i)%name) .ne. trim(field) ) cycle
                if( iset .ne. 0 ) call ffdev_utils_exit(DEV_ERR,1,'Ambiguous target set name: '//trim(field))
                iset = i
            end do
            if( iset .eq. 0 ) call ffdev_utils_exit(DEV_ERR,1,'Unknown target set name: '//trim(field))
            if( err_item%SetMask(iset) ) call ffdev_utils_exit(DEV_ERR,1,'Repeated target set name: '//trim(field))
            err_item%SetMask(iset) = .true.
        end do
        if( .not. any(err_item%SetMask) ) call ffdev_utils_exit(DEV_ERR,1,'The sets keyword requires target set names!')

        write(DEV_OUT,'(a)',advance='no') 'Target sets (sets)                     ='
        do i=1,nsets
            if( err_item%SetMask(i) ) write(DEV_OUT,'(1x,a)',advance='no') trim(sets(i)%name)
        end do
        write(DEV_OUT,*)
    else
        write(DEV_OUT,'(a)') 'Target sets (sets)                     =          all                  (default)'
    end if

110  format ('Error enabled (enabled)                = ',a12)
115  format ('Error enabled (enabled)                = ',a12,'                  (default)')
130  format ('Print error summary (summary)          = ',a12)
135  format ('Print error summary (summary)          = ',a12,'                  (default)')
150  format ('Scale factor (scale_fac)               = ',f21.8)
155  format ('Scale factor (scale_fac)               = ',f21.8,'         (default)')
120  format ('Error weight (weight)                  = ',f21.8)
125  format ('Error weight (weight)                  = ',f21.8,'         (default)')
160  format ('Error mode (mode)                      = ',a12)
165  format ('Error mode (mode)                      = ',a12,'                  (default)')
140  format ('Only FFopt related (onlyffopt)         = ',a12)
145  format ('Only FFopt related (onlyffopt)         = ',a12,'                  (default)')
180  format ('Sensitivity and Identifiability (sia)  = ',a12)
185  format ('Sensitivity and Identifiability (sia)  = ',a12,'                  (default)')
190  format ('Print sensitivity matrix (sia_matrix)  = ',a12)
195  format ('Print sensitivity matrix (sia_matrix)  = ',a12,'                  (default)')

end subroutine load_errfce

!===============================================================================
! Subroutine:  set_title_errfce
!===============================================================================

subroutine set_title_errfce(err_item)

    implicit none
    class(ErrorFceType)    :: err_item
    ! --------------------------------------------------------------------------

    ! disable unused variable warning
    ignored_arg__ = same_type_as(err_item,err_item)

end subroutine set_title_errfce

!===============================================================================

logical function is_required(err_item,opt_only)

    implicit none
    class(ErrorFceType),intent(in) :: err_item
    logical,intent(in)             :: opt_only

    is_required = err_item%Enabled .or. (.not. opt_only .and. (err_item%PrintSummary .or. err_item%SIA))

end function is_required

!===============================================================================
! Subroutine:  setup_domains_errfce
!===============================================================================

subroutine setup_domains_errfce(err_item)

    implicit none
    class(ErrorFceType) :: err_item
    ! --------------------------------------------------------------------------

    ! disable unused variable warning
    ignored_arg__ = same_type_as(err_item,err_item)

end subroutine setup_domains_errfce

!===============================================================================
! Subroutine:  calc_errfce
!===============================================================================

subroutine calc_errfce(err_item)

    implicit none
    class(ErrorFceType) :: err_item
    ! --------------------------------------------------------------------------

    err_item%RepValue       = 0.0d0

end subroutine calc_errfce

!===============================================================================
! Subroutine:  print_individual_summary_errfce
!===============================================================================

subroutine print_individual_summary_errfce(err_item)

    implicit none
    class(ErrorFceType) :: err_item
    ! --------------------------------------------------------------------------

    ! disable unused variable warning
    ignored_arg__ = same_type_as(err_item,err_item)

end subroutine print_individual_summary_errfce

!===============================================================================
! Subroutine:  print_set_summary_errfce
!
! printsum on entry   Mode    Action
! .false.             Query   Set printsum to .true. if a summary is available.
!                             Otherwise leave it .false. Return without printing.
! .true.              Print   Print the summary if available.
!===============================================================================

subroutine print_set_summary_errfce(err_item,set,printsum)

    use ffdev_targetset_dat

    implicit none
    class(ErrorFceType) :: err_item
    type(TARGETSET)     :: set
    logical             :: printsum
    ! --------------------------------------------------------------------------

    ! disable unused variable warning
    ignored_arg__ = same_type_as(err_item,err_item)
    ignored_arg__ = same_type_as(set,set)
    ignored_arg__ = printsum .eqv. printsum

end subroutine print_set_summary_errfce

!===============================================================================
! Subroutine:  print_pts_summary_errfce
!
! printsum on entry   Mode    Action
! .false.             Query   Set printsum to .true. if a summary is available.
!                             Otherwise leave it .false. Return without printing.
! .true.              Print   Print the summary if available.
!===============================================================================

subroutine print_pts_summary_errfce(err_item,top,geo,printsum)

    use ffdev_topology_dat
    use ffdev_geometry_dat

    implicit none
    class(ErrorFceType) :: err_item
    type(TOPOLOGY)      :: top
    type(GEOMETRY)      :: geo
    logical             :: printsum
    ! --------------------------------------------------------------------------

    ! disable unused variable warning
    ignored_arg__ = same_type_as(err_item,err_item)
    ignored_arg__ = same_type_as(top,top)
    ignored_arg__ = same_type_as(geo,geo)
    ignored_arg__ = printsum .eqv. printsum

end subroutine print_pts_summary_errfce

!===============================================================================
! Subroutine:  print_sia_summary_errfce
!===============================================================================

subroutine print_sia_summary_errfce(err_item)

    implicit none
    class(ErrorFceType) :: err_item

    ignored_arg__ = same_type_as(err_item,err_item)

end subroutine print_sia_summary_errfce

! ------------------------------------------------------------------------------

end module ffdev_errors_dat
