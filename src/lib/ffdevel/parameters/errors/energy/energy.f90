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

module ffdev_err_energy

use ffdev_constants
use ffdev_variables
use ffdev_errors_dat

!===============================================================================

private :: prepare_energy_sets, center_energy_rows
private :: energy_observation, energy_sia, collect_energy_set, evaluate_energy, absolute_residual

integer,parameter,private          :: REF_EXPLICIT = 0
integer,parameter,private          :: REF_CENTERED = 1
integer,parameter,private          :: REF_GROUP_CENTERED = 2
character(len=14),parameter,private :: REF_NAMES(0:2) = [character(14) :: 'explicit', 'centered', 'group_centered']

type, private :: ENERGY_SET
    logical                  :: selected
    integer                  :: count = 0
    integer,allocatable      :: ids(:)
    real(DEVDP),allocatable  :: weights(:)
    real(DEVDP)              :: sumw = 0.0d0
    real(DEVDP)              :: anchor = 0.0d0, shift = 0.0d0  ! offset parts in kcal/mol
end type ENERGY_SET

type, extends(ErrorFceType) :: TypeEFTEnergy

    integer         :: ReferenceMode
    integer         :: EnergyErrorMode
    logical         :: EnableMaxFilter
    real(DEVDP)     :: MaxTargetEnergy
    logical         :: EnableMinFilter
    real(DEVDP)     :: MinTargetEnergy

    contains
        ! executive methods
        procedure   :: init_errfce                      => ffdev_err_energy_init
        procedure   :: load_errfce                      => ffdev_err_energy_ctrl
        procedure   :: set_title_errfce                 => ffdev_err_energy_set_title
        procedure   :: setup_domains_errfce             => ffdev_err_energy_setup_domains_errfce
        procedure   :: calc_errfce                      => ffdev_err_energy_error
        procedure   :: print_individual_summary_errfce  => ffdev_err_energy_summary
        procedure   :: print_sia_summary_errfce         => energy_sia
end type TypeEFTEnergy

contains

! ==============================================================================
! subroutine ffdev_err_energy_init
! Initialize err_item with the default explicit reference and absolute scale.
! ==============================================================================

subroutine ffdev_err_energy_init(err_item)

    implicit none
    class(TypeEFTEnergy)    :: err_item
    ! --------------------------------------------------------------------------

    call err_item%ErrorFceType%init_errfce()

    err_item%ReferenceMode      = REF_EXPLICIT
    err_item%EnergyErrorMode    = EE_ABS
    err_item%EnableMaxFilter    = .false.
    err_item%MaxTargetEnergy    = 0.0
    err_item%EnableMinFilter    = .false.
    err_item%MinTargetEnergy    = 0.0

end subroutine ffdev_err_energy_init

! ==============================================================================
! subroutine ffdev_err_energy_ctrl
! Read and validate the energy options for err_item from control file fin.
! ==============================================================================

subroutine ffdev_err_energy_ctrl(err_item,fin)

    use ffdev_control_utils
    use ffdev_utils
    use prmfile

    implicit none
    class(TypeEFTEnergy) :: err_item
    type(PRMFILE_TYPE)   :: fin
    ! --------------------------------------------------------------------------

    call err_item%ErrorFceType%load_errfce(fin)

    ! Centering is defined only for absolute energy differences.
    call ffdev_ctrl_read_keyitem(fin,'Error scale (scale)',EE_NAMES,err_item%EnergyErrorMode)
    call ffdev_ctrl_read_keyitem(fin,'Energy reference (reference)',REF_NAMES,err_item%ReferenceMode)
    if( err_item%ReferenceMode /= REF_EXPLICIT .and. err_item%EnergyErrorMode /= EE_ABS ) then
        call ffdev_utils_exit(DEV_ERR,1,'Energy reference '//trim(REF_NAMES(err_item%ReferenceMode))//' requires scale abs.')
    end if

    ! Read independent upper and lower target energy limits in kcal/mol.
    call ffdev_ctrl_read_logical(fin,'Enable max energy filter (maxfilter)',err_item%EnableMaxFilter)
    call ffdev_ctrl_read_real8(fin,'Max target energy (maxvalue)',err_item%MaxTargetEnergy,'F21.8')
    call ffdev_ctrl_read_logical(fin,'Enable min energy filter (minfilter)',err_item%EnableMinFilter)
    call ffdev_ctrl_read_real8(fin,'Min target energy (minvalue)',err_item%MinTargetEnergy,'F21.8')

end subroutine ffdev_err_energy_ctrl

!===============================================================================
! Subroutine:  ffdev_err_energy_set_title
!===============================================================================

subroutine ffdev_err_energy_set_title(err_item)

    implicit none
    class(TypeEFTEnergy)    :: err_item
    ! --------------------------------------------------------------------------

    err_item%Title = 'Energy'

end subroutine ffdev_err_energy_set_title

!===============================================================================
! Subroutine:  ffdev_err_energy_setup_domains_errfce
!===============================================================================

subroutine ffdev_err_energy_setup_domains_errfce(err_item)

    implicit none
    class(TypeEFTEnergy)    :: err_item
    ! --------------------------------------------------------------------------

    ignored_arg__ = same_type_as(err_item,err_item)
    errors_calc_ene = .true.

end subroutine ffdev_err_energy_setup_domains_errfce

! ==============================================================================
! subroutine collect_energy_set
! Select observations for penalty item in global set i. Return point IDs,
! effective weights and the anchored MM minus QM mean (kcal/mol) in group.
! ==============================================================================

subroutine collect_energy_set(item,i,group)

    use ieee_arithmetic, only: ieee_is_finite
    use ffdev_targetset_dat, only: sets
    use ffdev_utils, only: ffdev_utils_exit

    implicit none
    class(TypeEFTEnergy),intent(in) :: item
    integer,intent(in)              :: i
    type(ENERGY_SET),intent(out)    :: group
    ! -------------------------------------------
    integer                         :: j
    real(DEVDP)                     :: w,difference
    ! --------------------------------------------------------------------------

    group%selected = item%is_set_selected(i) .and. .not. sets(i)%isref
    if( .not. group%selected ) return
    if( item%ReferenceMode == REF_EXPLICIT .and. sets(i)%nrefs < 1 ) return

    allocate(group%ids(sets(i)%ngeos),group%weights(sets(i)%ngeos))
    do j=1,sets(i)%ngeos
        associate(g => sets(i)%geo(j))
            if( .not. energy_observation(item,g) ) cycle
            w = item%get_pts_weight(i,j)
            if( item%ReferenceMode /= REF_EXPLICIT ) then
                if( .not. ieee_is_finite(w) .or. w < 0.0d0 ) then
                    call ffdev_utils_exit(DEV_ERR,1,'Centered energy requires finite nonnegative weights.')
                end if
            end if
            if( w == 0.0d0 ) cycle
            group%count = group%count + 1
            group%ids(group%count) = j
            group%weights(group%count) = w
            group%sumw = group%sumw + w

            ! Remove the common origin before summation, including for singletons.
            if( item%ReferenceMode == REF_EXPLICIT ) cycle
            difference = g%total_ene - g%trg_energy
            if( group%count == 1 ) group%anchor = difference
            group%shift = group%shift + w*(difference-group%anchor)
        end associate
    end do
    if( group%sumw > 0.0d0 ) group%shift = group%shift/group%sumw

end subroutine collect_energy_set

! ==============================================================================
! subroutine prepare_energy_sets
! Collect eligible observations for item in groups indexed by global set.
! For group_centered, combine the anchored set means into one offset (kcal/mol).
! ==============================================================================

subroutine prepare_energy_sets(item,groups)

    implicit none
    class(TypeEFTEnergy),intent(in) :: item
    type(ENERGY_SET),intent(out)    :: groups(:)
    ! -------------------------------------------
    integer                         :: i
    real(DEVDP)                     :: anchor,shift,total
    ! --------------------------------------------------------------------------

    total = 0.0d0
    shift = 0.0d0
    do i=1,size(groups)
        call collect_energy_set(item,i,groups(i))
        if( item%ReferenceMode /= REF_GROUP_CENTERED ) cycle
        if( groups(i)%count == 0 ) cycle

        ! Express every mean relative to the first point in the selection.
        if( total == 0.0d0 ) anchor = groups(i)%anchor
        shift = shift + groups(i)%sumw*((groups(i)%anchor-anchor)+groups(i)%shift)
        total = total + groups(i)%sumw
    end do
    if( total > 0.0d0 ) then
        groups%anchor = anchor
        groups%shift = shift/total
    end if

end subroutine prepare_energy_sets

! ==============================================================================
! function absolute_residual
! Return the signed energy residual (kcal/mol) for geometry j in set i
! after applying the two offset parts in group (both zero for explicit).
! ==============================================================================

real(DEVDP) function absolute_residual(i,j,group)

    use ffdev_targetset_dat, only: sets

    implicit none
    integer,intent(in)           :: i,j
    type(ENERGY_SET),intent(in)  :: group
    ! --------------------------------------------------------------------------

    associate(g => sets(i)%geo(j))
        absolute_residual = ((g%total_ene-g%trg_energy)-group%anchor)-group%shift
    end associate

end function absolute_residual

! ==============================================================================
! subroutine ffdev_err_energy_error
! Store the pooled unscaled energy RMSE in err_item.
! ==============================================================================

subroutine ffdev_err_energy_error(err_item)

    implicit none
    class(TypeEFTEnergy) :: err_item
    ! --------------------------------------------------------------------------

    err_item%RepValue = evaluate_energy(err_item,.false.)

end subroutine ffdev_err_energy_error

! ==============================================================================
! function evaluate_energy
! Return the pooled RMSE for item (kcal/mol for abs, dimensionless otherwise).
! When report is true, also print the per-set statistics on the active scale.
! ==============================================================================

real(DEVDP) function evaluate_energy(item,report)

    use ffdev_targetset_dat, only: sets,nsets
    use ffdev_errors_utils, only: ffdev_errors_utils_scale_to_string

    implicit none
    class(TypeEFTEnergy),intent(in) :: item
    logical,intent(in)              :: report
    ! -------------------------------------------
    type(ENERGY_SET),target  :: groups(nsets)
    type(ENERGY_SET),pointer :: group
    integer                         :: i,j,k,npts
    real(DEVDP)                     :: err,square,set_sum,total,totw
    ! --------------------------------------------------------------------------

    if( report ) then
        write(DEV_OUT,'(/,a,a)') '# Energy reference mode: ',trim(REF_NAMES(item%ReferenceMode))
        write(DEV_OUT,'(a,a)') '# Per-set energy errors, scale: ',trim(ffdev_errors_utils_scale_to_string(item%EnergyErrorMode))
        write(DEV_OUT,'(a)') '# OFFSET relative to stored energies (kcal/mol), RMSE in kcal/mol for abs, dimensionless otherwise'
        if( item%ReferenceMode == REF_CENTERED ) then
            write(DEV_OUT,'(a)') '# Singletons retain their weight with zero residual and sensitivity.'
        else if( item%ReferenceMode == REF_GROUP_CENTERED ) then
            write(DEV_OUT,'(a)') '# One offset is shared by all selected sets in this energy section.'
        end if
        write(DEV_OUT,10) '# SET','NPTS','SUM(W)','OFFSET','RMSE','NAME'
    end if

    ! Accumulate in point order to retain the explicit penalty rounding.
    npts = 0
    total = 0.0d0
    totw = 0.0d0
    call prepare_energy_sets(item,groups)
    do i=1,nsets
        group => groups(i)
        if( .not. group%selected ) cycle
        set_sum = 0.0d0
        do k=1,group%count
            j = group%ids(k)
            err = absolute_residual(i,j,group)
            associate(g => sets(i)%geo(j))
                select case(item%EnergyErrorMode)
                    case(EE_REL)
                        err = err/g%trg_energy
                    case(EE_LOG)
                        err = log(g%total_ene) - log(g%trg_energy)
                end select
            end associate
            square = group%weights(k)*err**2
            total = total + square
            totw = totw + group%weights(k)
            set_sum = set_sum + square
        end do

        if( .not. report ) cycle
        npts = npts + group%count
        if( group%count > 0 ) then
            write(DEV_OUT,20) i,group%count,group%sumw,group%anchor+group%shift,sqrt(set_sum/group%sumw),trim(sets(i)%name)
        else
            write(DEV_OUT,30) i,0,group%sumw,'N/A','N/A',trim(sets(i)%name)
        end if
    end do

    evaluate_energy = 0.0d0
    if( totw > 0.0d0 ) evaluate_energy = sqrt(total/totw)
    if( report ) then
        write(DEV_OUT,40) '# ALL',npts,totw,'N/A',evaluate_energy
        if( npts == 0 ) write(DEV_OUT,'(a)') '# No eligible energy observations available.'
    end if

10 format(a5,3x,a9,3(1x,a21),1x,a)
20 format(i7,1x,i9,3(1x,es21.12e3),1x,a)
30 format(i7,1x,i9,1x,es21.12e3,2(1x,a21),1x,a)
40 format(a5,3x,i9,1x,es21.12e3,1x,a21,1x,es21.12e3)

end function evaluate_energy

! ==============================================================================
! subroutine ffdev_err_energy_summary
! Print per-set statistics and point diagnostics for err_item.
! ==============================================================================

subroutine ffdev_err_energy_summary(err_item)

    use ffdev_targetset_dat
    use ffdev_geometry

    implicit none
    class(TypeEFTEnergy) :: err_item
    ! --------------------------------------------
    real(DEVDP)         :: aerr,aserr
    real(DEVDP)         :: rerr,rserr
    real(DEVDP)         :: lerr,lserr,maxerr,atotw,rtotw,ltotw,w
    integer             :: i,j,k
    logical             :: centered
    type(ENERGY_SET),target  :: groups(nsets)
    type(ENERGY_SET),pointer :: group
    real(DEVDP)         :: rmse
    ! --------------------------------------------------------------------------

    if( .not. err_item%PrintSummary ) return

    rmse = evaluate_energy(err_item,.true.)
    centered = err_item%ReferenceMode /= REF_EXPLICIT
    write(DEV_OUT,*)
    write(DEV_OUT,5)
    if( centered ) then
        write(DEV_OUT,'(a)') '# SET GeoID                Weight          E(MM)-OFFSET                E(TGR)             Residual'
    else
        write(DEV_OUT,10,ADVANCE='NO')
        write(DEV_OUT,50)
        write(DEV_OUT,20,ADVANCE='NO')
        write(DEV_OUT,60)
    end if

    aserr = 0.0d0
    rserr = 0.0d0
    lserr = 0.0d0
    atotw = 0.0d0
    rtotw = 0.0d0
    ltotw = 0.0d0

    maxerr = 0.0d0

    call prepare_energy_sets(err_item,groups)
    do i=1,nsets
        group => groups(i)
        do k=1,group%count
            j = group%ids(k)
            w = group%weights(k)
            aerr = absolute_residual(i,j,group)
            aserr = aserr + w * aerr**2
            atotw  = atotw + w

            if( abs(aerr) .gt. abs(maxerr) ) then
                maxerr = aerr
            end if

            ! Centered totals have no meaningful relative or logarithmic error.
            if( centered ) then
                associate(g => sets(i)%geo(j))
                    write(DEV_OUT,'(i5,1x,i5,4(1x,es21.12e3))') i,j,w,(g%total_ene-group%anchor)-group%shift,g%trg_energy,aerr
                end associate
                cycle
            end if

            ! relative
            rerr  = 0.0
            if( sets(i)%geo(j)%trg_energy .gt. 0 ) then
                rerr  = (sets(i)%geo(j)%total_ene - sets(i)%geo(j)%trg_energy)/sets(i)%geo(j)%trg_energy
                rserr = rserr + w * rerr**2
                rtotw  = rtotw + w
            end if
            ! log
            lerr  = 0.0
            if( (sets(i)%geo(j)%trg_energy .gt. 0) .and. (sets(i)%geo(j)%total_ene .gt. 0) ) then
                lerr  = log(sets(i)%geo(j)%total_ene) - log(sets(i)%geo(j)%trg_energy)
                lserr = lserr + w * lerr**2
                ltotw  = ltotw + w
            end if

            write(DEV_OUT,30,ADVANCE='NO') i, j, w, &
                              sets(i)%geo(j)%total_ene, sets(i)%geo(j)%trg_energy, aerr, rerr*100.0d0, lerr

            write(DEV_OUT,70) sets(i)%geo(j)%bond_ene, sets(i)%geo(j)%angle_ene, sets(i)%geo(j)%dih_ene, &
                              sets(i)%geo(j)%impropr_ene, sets(i)%geo(j)%dih_ene + sets(i)%geo(j)%impropr_ene, &
                              sets(i)%geo(j)%ele_ene, sets(i)%geo(j)%ele14_ene, &
                              sets(i)%geo(j)%ele_ene + sets(i)%geo(j)%ele14_ene, &
                              sets(i)%geo(j)%rep_ene, sets(i)%geo(j)%rep14_ene, sets(i)%geo(j)%rep_ene + sets(i)%geo(j)%rep14_ene, &
                              sets(i)%geo(j)%dis_ene, sets(i)%geo(j)%dis14_ene, sets(i)%geo(j)%dis_ene + sets(i)%geo(j)%dis14_ene, &
                              sets(i)%geo(j)%bond_ene + sets(i)%geo(j)%angle_ene      &
                               + sets(i)%geo(j)%dih_ene + sets(i)%geo(j)%impropr_ene, &
                              sets(i)%geo(j)%ele_ene + sets(i)%geo(j)%ele14_ene  &
                               + sets(i)%geo(j)%rep_ene + sets(i)%geo(j)%rep14_ene  &
                               + sets(i)%geo(j)%dis_ene + sets(i)%geo(j)%dis14_ene, &
                              sets(i)%geo(j)%solel_ene, sets(i)%geo(j)%solnp_ene

            if( Verbosity .ge. DEV_VERBOSITY_FULL ) then
                call ffdev_geometry_info_ene(sets(i)%geo(j))
                write(DEV_OUT,*)
            end if

        end do
        if( group%count > 0 .and. .not. centered ) then
            write(DEV_OUT,20,ADVANCE='NO')
            write(DEV_OUT,60)
        end if
    end do

    if( centered ) then
        write(DEV_OUT,'(a,es21.12e3)') '# Maximum signed error (MSE)          =  ',maxerr
        write(DEV_OUT,'(a,es21.12e3)') '# Root mean square error (RMSE)       =  ',rmse
        return
    end if

    if( atotw .gt. 0 ) then
        aserr = sqrt(aserr / atotw)
    end if
    if( rtotw .gt. 0 ) then
        rserr = sqrt(rserr / rtotw)
    end if
    if( ltotw .gt. 0 ) then
        lserr = sqrt(lserr / ltotw)
    end if

    write(DEV_OUT,35)  maxerr
    write(DEV_OUT,40)  aserr, rserr*100.0d0, lserr
    write(DEV_OUT,45)  err_item%Weight*aserr, err_item%Weight*rserr*100.0d0, err_item%Weight*lserr

 5 format('# Energy errors')
10 format('# SET GeoID Weight      E(MM)     E(TGR)     Err(E) relErr%(E)  logErr(E) | ')
20 format('# --- ----- ------ ---------- ---------- ---------- ---------- ---------- | ')
30 format(I5,1X,I5,1X,F6.3,1X,F10.3,1X,F10.3,1X,F10.3,1X,F10.3,1X,F10.3,3X)

35 format('# Maximum signed error (MSE)          =  ',F10.3)
40 format('# Root mean square error (RMSE)       =  ',F10.3,1X,F10.3,1X,F10.3)
45 format('# Final RMSE (all weights)            =  ',F10.3,1X,F10.3,1X,F10.3)

50 format('     Ebonds    Eangles      Etors      Eimps  Edih(t+i)        Eel      E14el    Etotele' &
          '       Erep     E14rep    Etotrep      Edisp    E14disp   Etotdisp        Ebn        Enb     Esolel     Esolnp')
60 format(' ---------- ---------- ---------- ---------- ---------- ---------- ---------- ----------' &
          ' ---------- ---------- ---------- ---------- ---------- ---------- ---------- ---------- ---------- ----------')
70 format(18(1X,F10.3))

end subroutine ffdev_err_energy_summary

! ------------------------------------------------------------------------------

!===============================================================================
! function energy_observation
! Return whether geo has a usable target within item filters and scale domain.
!===============================================================================

logical function energy_observation(item,geo)

    use ffdev_geometry_dat, only: GEOMETRY

    implicit none
    class(TypeEFTEnergy),intent(in) :: item
    type(GEOMETRY),intent(in)       :: geo
    ! --------------------------------------------------------------------------

    energy_observation = .false.
    if( .not. geo%trg_ene_loaded ) return
    ! The optimizer marks even failed runs as optimized. Preserve the legacy
    ! explicit status check, but keep failures out of both centered means.
    if( geo%trg_crd_optfailed ) then
        if( .not. geo%trg_crd_optimized .or. item%ReferenceMode /= REF_EXPLICIT ) return
    end if
    if( item%EnableMaxFilter .and. geo%trg_energy > item%MaxTargetEnergy ) return
    if( item%EnableMinFilter .and. geo%trg_energy < item%MinTargetEnergy ) return
    select case(item%EnergyErrorMode)
        case(EE_ABS)
            energy_observation = .true.
        case(EE_REL)
            energy_observation = geo%trg_energy > 0.0d0
        case(EE_LOG)
            energy_observation = geo%trg_energy > 0.0d0 .and. geo%total_ene > 0.0d0
    end select
end function energy_observation

!===============================================================================
! subroutine center_energy_rows
! Center folded, unweighted derivatives from first through the last row of sia.
! Obtain effective weights from item using the original set and geometry IDs.
! Apply square-root weights here and leave global normalization to SIA reporting.
! ==============================================================================

subroutine center_energy_rows(item,sia,first)

    use ffdev_sia_dat, only: SIA_TYPE

    implicit none
    class(TypeEFTEnergy),intent(in) :: item
    type(SIA_TYPE),intent(inout)    :: sia
    integer,intent(in)              :: first
    ! -------------------------------------------
    integer                         :: k
    real(DEVDP)                     :: total,weights(first:sia%nrows)
    real(DEVDP)                     :: anchor(size(sia%ids)),shift(size(sia%ids))
    ! --------------------------------------------------------------------------

    if( first > sia%nrows ) return

    ! Anchor the weighted mean to remove constant columns exactly.
    anchor = sia%jac(first,:)
    shift = 0.0d0
    total = 0.0d0
    do k=first,sia%nrows
        weights(k) = item%get_pts_weight(sia%source(1,k),sia%source(2,k))
        sia%jac(k,:) = sia%jac(k,:) - anchor
        shift = shift + weights(k)*sia%jac(k,:)
        total = total + weights(k)
    end do

    shift = shift/total
    do k=first,sia%nrows
        sia%jac(k,:) = sqrt(weights(k))*(sia%jac(k,:)-shift)
    end do

end subroutine center_energy_rows

! ==============================================================================
! subroutine energy_sia
! Report normalized energy sensitivities for err_item using global point weights.
! ==============================================================================

subroutine energy_sia(err_item)
    
    use ffdev_targetset_dat, only: sets,nsets
    use ffdev_sia_dat, only: SIA_TYPE
    use ffdev_sia_core, only: ffdev_sia_init, ffdev_sia_report, ffdev_sia_energy_row, ffdev_sia_add_block
    use ffdev_errors_utils, only: ffdev_errors_utils_scale_to_string

    implicit none
    class(TypeEFTEnergy)    :: err_item
    ! -------------------------------------------
    type(SIA_TYPE)          :: sia
    integer                 :: i,j,k,r,n,point,first
    logical                 :: need_refs
    real(DEVDP)             :: totw,scale,w
    real(DEVDP),allocatable :: grad(:),refgrad(:)
    type(ENERGY_SET)        :: group
    character(64)           :: title
    ! --------------------------------------------------------------------------

    call ffdev_sia_init(sia)
    n = size(sia%column)
    allocate(grad(n),refgrad(n))
    totw = 0.0d0
    title = 'Energy '//trim(ffdev_errors_utils_scale_to_string(err_item%EnergyErrorMode))
    if( err_item%ReferenceMode /= REF_EXPLICIT ) title = trim(title)//' '//trim(REF_NAMES(err_item%ReferenceMode))
    observations: do i=1,nsets
        if( size(sia%ids) == 0 ) exit
        call collect_energy_set(err_item,i,group)
        if( group%count == 0 ) cycle

        ! A reference derivative cancels within a set, but can differ between
        ! sets sharing one offset. In that case differentiate stored energies.
        first = sia%nrows + 1
        refgrad = 0.0d0
        need_refs = err_item%ReferenceMode /= REF_CENTERED
        do point=1,group%count
            j = group%ids(point)
            w = group%weights(point)
            associate(g => sets(i)%geo(j))
                if( need_refs ) then
                    do k=1,sets(i)%nrefs
                        r = sets(i)%refs(k)
                        call ffdev_sia_energy_row(sets(r)%top,sets(r)%geo(1),grad)
                        refgrad = refgrad+grad
                    end do
                    need_refs = .false.
                end if
                totw = totw+w
                scale = 1.0d0
                if( err_item%ReferenceMode == REF_EXPLICIT ) scale = sqrt(w)
                select case(err_item%EnergyErrorMode)
                    case(EE_REL)
                        scale = scale/g%trg_energy
                    case(EE_LOG)
                        scale = scale/g%total_ene
                end select
                call ffdev_sia_energy_row(sets(i)%top,g,grad,refgrad,scale)
                call ffdev_sia_add_block(sia,reshape(grad,[1,n]),i,j)
            end associate
        end do
        if( err_item%ReferenceMode == REF_CENTERED ) call center_energy_rows(err_item,sia,first)
    end do observations
    if( err_item%ReferenceMode == REF_GROUP_CENTERED ) call center_energy_rows(err_item,sia,1)
    call ffdev_sia_report(sia,trim(title),totw,err_item%PrintSIAMatrix,err_item%SIAInfo)
end subroutine energy_sia

! ------------------------------------------------------------------------------

end module ffdev_err_energy
