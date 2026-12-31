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

! Physical error sections that implement the SIA row builder.
character(*),parameter :: SIA_SOURCES = 'energy zgrad cvpgrad ihess bonds angles dihedrals impropers nbdists rmsd'

integer,parameter       :: EE_ABS       = 0 ! absolute
integer,parameter       :: EE_REL       = 1 ! relative
integer,parameter       :: EE_LOG       = 2 ! log

character(len=3),parameter :: EE_NAMES(0:2) = ['abs', 'rel', 'log']

! ------------------------------------------------------------------------------

integer,parameter       :: EM_WE2IS2    = 0 ! w * e^2 / s^2
integer,parameter       :: EM_WEIS      = 1 ! w * e / s

character(len=16),parameter :: EM_NAMES(0:1) = &
    [character(len=16) :: 'we2is2', 'weis']

! ------------------------------------------------------------------------------

integer,parameter :: WM_AUTO            = 0
integer,parameter :: WM_UNIFORM         = 1
integer,parameter :: WM_BOLTZMANN       = 2

character(len=16),parameter :: WM_NAMES(0:2) = &
    [character(len=16) :: 'auto', 'uniform', 'boltzmann']

! ------------------------------------------------------------------------------

integer,parameter :: WR_SET_MIN         = 0
integer,parameter :: WR_SELECTED_MIN    = 1
integer,parameter :: WR_TARGET          = 2

character(len=16),parameter :: WR_NAMES(0:2) = &
    [character(len=16) :: 'set_min', 'selected_min', 'target']

! ------------------------------------------------------------------------------

type PointWeightsType
    real(DEVDP),allocatable :: values(:)
end type PointWeightsType

private :: prepare_point_weights

! base class for error function ------------------------------------------------
type ErrorFceType
    character(32)               :: Section = ''     ! physical source key for combined SIA
    ! setup
    logical                     :: Enabled          ! enable the error as the part of the optimized objective function
    logical                     :: PrintSummary     ! print error summary
    logical                     :: SIA              ! Sensitivity and Identifiability Analysis
    logical                     :: PrintSIAMatrix   ! print sensitivity matrix rows
    logical                     :: OnlyFFOpt        ! consider items that are related to optimized parameters
    real(DEVDP)                 :: ScaleFac         ! scale factor
    real(DEVDP)                 :: Weight           ! weight of error function
    logical,allocatable         :: SetMask(:)       ! global target set indices, unallocated selects all

    ! calculated
    type(SIA_BLOCK)             :: SIAInfo          ! compact sensitivity rows for the current summary
    character(MAX_TITLE)        :: Title            ! short description

    real(DEVDP)                 :: SummaryWeight    ! current printed point

    ! per point weighting
    real(DEVDP)                 :: WTemperature     ! Boltzmann temperature in K
    integer                     :: WReference       ! set_min, selected_min, target
    integer                     :: WMode            ! auto, uniform, boltzmann
    real(DEVDP)                 :: WMaxEne          ! cutoff in kcal/mol, negative disables filtering

    type(PointWeightsType),allocatable :: PointWeights(:)

    ! values
    integer                     :: ErrorMode    ! w * e^2 / s^2 | w * e / s
    real(DEVDP)                 :: RepValue     ! point-weighted error before penalty scaling and weighting

    contains
        ! executive methods
        procedure               :: init_errfce
        procedure               :: load_errfce
        procedure               :: set_title_errfce
        procedure               :: get_pts_weight
        procedure               :: is_set_selected
        procedure               :: is_required
        procedure               :: setup_domains_errfce
        procedure               :: calc_errfce
        procedure               :: print_individual_summary_errfce
        procedure               :: print_set_summary_errfce
        procedure               :: print_pts_summary_errfce
        procedure               :: finish_pts_summary
        procedure               :: print_sia_summary_errfce
end type ErrorFceType

! ------------------------------------------------------------------------------

type,extends(ErrorFceType) :: RegularizationType
    integer :: Realm
    integer :: Order
    integer :: TermCount = 0    ! number of parameters in the current penalty mean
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
    if( allocated(err_item%PointWeights) ) deallocate(err_item%PointWeights)

    err_item%WTemperature   = 300.0d0
    err_item%WReference     = WR_SET_MIN
    err_item%WMode          = WM_AUTO
    err_item%WMaxEne        = -1.0d0
    err_item%Title          = ''

    err_item%Enabled        = .false.
    err_item%PrintSummary   = .false.
    err_item%SIA            = .false.
    err_item%PrintSIAMatrix = .false.
    err_item%OnlyFFOpt      = .false.
    err_item%ScaleFac       = 1.0d0
    err_item%Weight         = 1.0d0

    err_item%SummaryWeight  = 0.0d0

    err_item%ErrorMode      = EM_WEIS
    err_item%RepValue       = 0.0d0

end subroutine init_errfce

! ==============================================================================
! subroutine prepare_point_weights
!
! Cache effective weights for err_item using fixed target energies (kcal/mol).
! Only the selected sets need storage. Reference structures do not define
! the common energy origin for the systems relative to them.
! ==============================================================================

subroutine prepare_point_weights(err_item)

    use ffdev_targetset_dat, only: sets,nsets
    use ffdev_utils

    implicit none
    class(ErrorFceType),intent(inout) :: err_item
    ! -------------------------------------------
    integer                           :: i,j
    real(DEVDP)                       :: origin,energy,w,exponent
    ! --------------------------------------------------------------------------

    if( allocated(err_item%PointWeights) ) deallocate(err_item%PointWeights)
    allocate(err_item%PointWeights(nsets))

    ! selected_min assumes comparable target energies across the selected sets.
    origin = 0.0d0
    if( err_item%WReference == WR_SELECTED_MIN ) then
        origin = huge(origin)
        do i=1,nsets
            if( .not. err_item%is_set_selected(i) .or. sets(i)%isref ) cycle
            j = sets(i)%mineneid
            if( j > 0 ) origin = min(origin,sets(i)%geo(j)%trg_energy)
        end do
        if( origin == huge(origin) ) origin = 0.0d0
    end if

    ! Apply the cutoff and Boltzmann factor once, without changing the geometry.
    ! Missing energies exclude points only when the weighting needs an energy.
    ! A zero input weight always excludes the point, even in uniform mode.
    do i=1,nsets
        if( .not. err_item%is_set_selected(i) ) cycle
        allocate(err_item%PointWeights(i)%values(sets(i)%ngeos))
        err_item%PointWeights(i)%values = 0.0d0
        if( err_item%WReference == WR_SET_MIN ) then
            j = sets(i)%mineneid
            if( j > 0 ) origin = sets(i)%geo(j)%trg_energy
        end if
        do j=1,sets(i)%ngeos
            w = sets(i)%geo(j)%weight
            if( w < 0.0d0 ) call ffdev_utils_exit(DEV_ERR,1,'Negative point weight!')
            if( w == 0.0d0 ) cycle
            if( err_item%WMode == WM_UNIFORM ) w = 1.0d0
            if( err_item%WMaxEne >= 0.0d0 .or. err_item%WMode == WM_BOLTZMANN ) then
                if( .not. sets(i)%geo(j)%trg_ene_loaded ) cycle
                energy = sets(i)%geo(j)%trg_energy - origin
                if( sets(i)%isref .and. err_item%WReference /= WR_TARGET ) energy = 0.0d0
                if( err_item%WMaxEne >= 0.0d0 .and. energy > err_item%WMaxEne ) cycle
                if( err_item%WMode == WM_BOLTZMANN ) then
                    exponent = -energy/(DEV_Rgas*err_item%WTemperature)
                    if( exponent > log(huge(w))-max(0.0d0,log(w)) ) then
                        call ffdev_utils_exit(DEV_ERR,1,'Boltzmann weight overflow. Check wreference.')
                    end if
                    w = w*exp(exponent)
                end if
            end if
            err_item%PointWeights(i)%values(j) = w
        end do
    end do

end subroutine prepare_point_weights

! ==============================================================================
! function get_pts_weight
!
! Return the dimensionless weight of point igeo in global set iset for
! err_item. Excluded observations have zero weight.
! ==============================================================================

real(DEVDP) function get_pts_weight(err_item,iset,igeo)

    use ffdev_targetset_dat, only: sets

    implicit none
    class(ErrorFceType),intent(in) :: err_item
    integer,intent(in)             :: iset,igeo
    ! --------------------------------------------------------------------------

    get_pts_weight = 0.0d0
    if( .not. err_item%is_set_selected(iset) ) return
    if( allocated(err_item%PointWeights) ) then
        get_pts_weight = err_item%PointWeights(iset)%values(igeo)
    else
        get_pts_weight = sets(iset)%geo(igeo)%weight
    end if

end function get_pts_weight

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

    use ieee_arithmetic, only: ieee_is_finite

    use ffdev_targetset_dat, only: sets,nsets
    use ffdev_control_utils
    use prmfile
    use ffdev_utils

    implicit none
    class(ErrorFceType) :: err_item
    type(PRMFILE_TYPE)  :: fin
    ! --------------------------------------------
    character(PRMFILE_MAX_PATH) :: field
    integer                     :: i,iset
    ! --------------------------------------------------------------------------

    ! Read common penalty settings.
    call ffdev_ctrl_read_logical(fin,'Error enabled (enabled)',err_item%Enabled)
    call ffdev_ctrl_read_logical(fin,'Print error summary (summary)',err_item%PrintSummary)
    call ffdev_ctrl_read_logical(fin,'Sensitivity and Identifiability (sia)',err_item%SIA)
    call ffdev_ctrl_read_logical(fin,'Print sensitivity matrix (sia_matrix)',err_item%PrintSIAMatrix)
    call ffdev_ctrl_read_real8(fin,'Scale factor (scale_fac)',err_item%ScaleFac,'F21.8')
    call ffdev_ctrl_read_real8(fin,'Error weight (weight)',err_item%Weight,'F21.8')
    if( err_item%Section == 'siareg' ) then
        if( .not. all(ieee_is_finite([err_item%ScaleFac,err_item%Weight])) ) &
            call ffdev_utils_exit(DEV_ERR,1,'SIAReg weight and scale_fac must be finite.')
    end if
    if( .not. (err_item%ScaleFac .gt. 0.0d0) ) then
        call ffdev_utils_exit(DEV_ERR,1,'scale_fac must be positive!')
    end if
    if( err_item%Section == 'siareg' ) then
        if( err_item%Weight < 0.0d0 ) call ffdev_utils_exit(DEV_ERR,1,'SIAReg weight must be nonnegative!')
    else if( .not. (err_item%Weight .gt. 0.0d0) ) then
        call ffdev_utils_exit(DEV_ERR,1,'weight must be positive!')
    end if
    call ffdev_ctrl_read_keyitem(fin,'Error mode (mode)',EM_NAMES,err_item%ErrorMode)
    call ffdev_ctrl_read_logical(fin,'Only FFopt related (onlyffopt)',err_item%OnlyFFOpt)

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

    ! Regularization terms have no observations.
    select type(err_item)
        class is(RegularizationType)
            return
    end select

    ! Read point weighting options for the selected target sets.
    call ffdev_ctrl_read_keyitem(fin,'Point weights (wmode)',WM_NAMES,err_item%WMode)
    call ffdev_ctrl_read_keyitem(fin,'Energy origin (wreference)',WR_NAMES,err_item%WReference)
    call ffdev_ctrl_read_positive_real8(fin,'Temperature (wtemperature)',err_item%WTemperature,fmt='F21.8')
    call ffdev_ctrl_read_real8(fin,'Maximum energy (wmaxene)',err_item%WMaxEne,'F21.8')
    call prepare_point_weights(err_item)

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
! Query or print the summary of err_item for global target set index iset.
!
! printsum on entry   Mode    Action
! .false.             Query   Set printsum to .true. if a summary is available.
!                             Otherwise leave it .false. Return without printing.
! .true.              Print   Print the summary if available.
!===============================================================================

subroutine print_set_summary_errfce(err_item,iset,printsum)

    implicit none
    class(ErrorFceType) :: err_item
    integer,intent(in)  :: iset
    logical             :: printsum
    ! --------------------------------------------------------------------------

    ! disable unused variable warning
    ignored_arg__ = same_type_as(err_item,err_item)
    ignored_arg__ = iset > 0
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

! ==============================================================================
! finish_pts_summary lets err_item report and reset any accumulated point
! statistics after a complete summary pass. Most items have no such totals.
! ==============================================================================

subroutine finish_pts_summary(err_item)

    implicit none
    class(ErrorFceType),intent(inout) :: err_item
    ! --------------------------------------------------------------------------

    err_item%SummaryWeight = 0.0d0

end subroutine finish_pts_summary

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
