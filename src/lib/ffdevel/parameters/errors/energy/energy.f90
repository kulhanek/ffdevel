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

private :: energy_observation, energy_sia, collect_energy_set, evaluate_energy, absolute_residual

character(*),parameter,private :: REF_EXPLICIT = 'explicit', REF_CENTERED = 'centered'

type, private :: ENERGY_SET
    logical                  :: selected
    integer                  :: count = 0
    integer,allocatable      :: ids(:)
    real(DEVDP),allocatable  :: weights(:)
    real(DEVDP)              :: sumw = 0.0d0
    real(DEVDP)              :: anchor = 0.0d0, shift = 0.0d0  ! offset parts in kcal/mol
end type ENERGY_SET

type, extends(ErrorFceType) :: TypeEFTEnergy

    character(8)    :: ReferenceMode
    integer         :: EnergyErrorMode
    logical         :: EnableMaxFilter
    real(DEVDP)     :: MaxTargetEnergy
    logical         :: EnableMinFilter
    real(DEVDP)     :: MinTargetEnergy

    contains
        ! executive methods
        procedure   :: init_errfce              => ffdev_err_energy_init
        procedure   :: load_errfce              => ffdev_err_energy_ctrl
        procedure   :: set_title_errfce         => ffdev_err_energy_set_title
        procedure   :: setup_domains_errfce     => ffdev_err_energy_setup_domains_errfce
        procedure   :: calc_errfce              => ffdev_err_energy_error
        procedure   :: print_individual_summary_errfce => ffdev_err_energy_summary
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

    use ffdev_errors_dat
    use ffdev_utils
    use ffdev_errors_utils
    use prmfile

    implicit none
    class(TypeEFTEnergy)        :: err_item
    type(PRMFILE_TYPE)          :: fin
    ! --------------------------------------------
    character(PRMFILE_MAX_PATH) :: string
    ! --------------------------------------------------------------------------

    call err_item%ErrorFceType%load_errfce(fin)

    if( prmfile_get_string_by_key(fin,'scale', string)) then
        err_item%EnergyErrorMode = ffdev_errors_utils_scale_from_string(string)
        write(DEV_OUT,140) ffdev_errors_utils_scale_to_string(err_item%EnergyErrorMode)
    else
        write(DEV_OUT,145) ffdev_errors_utils_scale_to_string(err_item%EnergyErrorMode)
    end if

    if( prmfile_get_string_by_key(fin,'reference',string) ) then
        select case(trim(string))
            case(REF_EXPLICIT,REF_CENTERED)
                err_item%ReferenceMode = trim(string)
            case default
                call ffdev_utils_exit(DEV_ERR,1,'Unknown energy reference "'//trim(string)//'". Use explicit or centered.')
        end select
        write(DEV_OUT,130) err_item%ReferenceMode
    else
        write(DEV_OUT,135) err_item%ReferenceMode
    end if
    if( err_item%ReferenceMode == REF_CENTERED .and. err_item%EnergyErrorMode /= EE_ABS ) then
        call ffdev_utils_exit(DEV_ERR,1,'Energy reference centered requires scale abs.')
    end if

    if( prmfile_get_logical_by_key(fin,'maxfilter', err_item%EnableMaxFilter)) then
        write(DEV_OUT,150) prmfile_onoff(err_item%EnableMaxFilter)
    else
        write(DEV_OUT,155) prmfile_onoff(err_item%EnableMaxFilter)
    end if
    if( prmfile_get_real8_by_key(fin,'maxvalue', err_item%MaxTargetEnergy)) then
        write(DEV_OUT,160) err_item%MaxTargetEnergy
    else
        write(DEV_OUT,165) err_item%MaxTargetEnergy
    end if

    if( prmfile_get_logical_by_key(fin,'minfilter', err_item%EnableMinFilter)) then
        write(DEV_OUT,170) prmfile_onoff(err_item%EnableMinFilter)
    else
        write(DEV_OUT,175) prmfile_onoff(err_item%EnableMinFilter)
    end if
    if( prmfile_get_real8_by_key(fin,'minvalue', err_item%MinTargetEnergy)) then
        write(DEV_OUT,180) err_item%MinTargetEnergy
    else
        write(DEV_OUT,185) err_item%MinTargetEnergy
    end if

130  format ('Energy reference (reference)           = ',a24)
135  format ('Energy reference (reference)           = ',a24,'      (default)')
140  format ('Error scale (scale)                    = ',a24)
145  format ('Error scale (scale)                    = ',a24,'      (default)')
150  format ('Enable max energy filter (maxfilter)   = ',a12)
155  format ('Enable max energy filter (maxfilter)   = ',a12,'                  (default)')
160  format ('Max target rnergy (maxvalue)           = ',f21.8)
165  format ('Max target rnergy (maxvalue)           = ',f21.8,'         (default)')
170  format ('Enable min energy filter (minfilter)   = ',a12)
175  format ('Enable min energy filter (minfilter)   = ',a12,'                  (default)')
180  format ('Min target rnergy (maxvalue)           = ',f21.8)
185  format ('Min target rnergy (maxvalue)           = ',f21.8,'         (default)')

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
            if( item%ReferenceMode == REF_CENTERED ) then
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
            if( item%ReferenceMode /= REF_CENTERED ) cycle
            difference = g%total_ene - g%trg_energy
            if( group%count == 1 ) group%anchor = difference
            group%shift = group%shift + w*(difference-group%anchor)
        end associate
    end do
    if( group%sumw > 0.0d0 ) group%shift = group%shift/group%sumw

end subroutine collect_energy_set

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
    type(ENERGY_SET)                :: group
    integer                         :: i,j,k,npts
    real(DEVDP)                     :: err,square,set_sum,total,totw
    ! --------------------------------------------------------------------------

    if( report ) then
        write(DEV_OUT,'(/,a,a)') '# Energy reference mode: ',item%ReferenceMode
        write(DEV_OUT,'(a,a)') '# Per-set energy errors, scale: ',trim(ffdev_errors_utils_scale_to_string(item%EnergyErrorMode))
        write(DEV_OUT,'(a)') '# OFFSET relative to stored energies (kcal/mol), RMSE in kcal/mol for abs, dimensionless otherwise'
        if( item%ReferenceMode == REF_CENTERED ) then
            write(DEV_OUT,'(a)') '# Singletons retain their weight with zero residual and sensitivity.'
        end if
        write(DEV_OUT,10) '# SET','NPTS','SUM(W)','OFFSET','RMSE','NAME'
    end if

    ! Accumulate in point order to retain the explicit penalty rounding.
    npts = 0
    total = 0.0d0
    totw = 0.0d0
    do i=1,nsets
        call collect_energy_set(item,i,group)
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
    type(ENERGY_SET)    :: group
    real(DEVDP)         :: rmse
    ! --------------------------------------------------------------------------

    if( .not. err_item%PrintSummary ) return

    rmse = evaluate_energy(err_item,.true.)
    centered = err_item%ReferenceMode == REF_CENTERED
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

    do i=1,nsets
        call collect_energy_set(err_item,i,group)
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
    type(GEOMETRY),intent(in)      :: geo
    ! --------------------------------------------------------------------------

    energy_observation = .false.
    if( .not. geo%trg_ene_loaded ) return
    ! The optimizer marks even failed runs as optimized. Preserve the legacy
    ! explicit status check, but keep failures out of both centered means.
    if( geo%trg_crd_optfailed ) then
        if( .not. geo%trg_crd_optimized .or. item%ReferenceMode == REF_CENTERED ) return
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
    integer                 :: i,j,k,r,n,point
    logical                 :: need_refs
    real(DEVDP)             :: totw,scale,w
    real(DEVDP),allocatable :: grad(:),refgrad(:),rows(:,:)
    type(ENERGY_SET)        :: group
    character(64)           :: title
    ! --------------------------------------------------------------------------

    call ffdev_sia_init(sia)
    n = size(sia%column)
    allocate(grad(n),refgrad(n))
    totw = 0.0d0
    title = 'Energy '//trim(ffdev_errors_utils_scale_to_string(err_item%EnergyErrorMode))
    if( err_item%ReferenceMode == REF_CENTERED ) title = trim(title)//' centered'
    observations: do i=1,nsets
        if( size(sia%ids) == 0 ) exit
        call collect_energy_set(err_item,i,group)
        if( group%count == 0 ) cycle

        ! Subtract the first raw derivative before averaging. Uniform reference
        ! derivatives cancel, and a singleton produces an exactly zero row.
        if( err_item%ReferenceMode == REF_CENTERED ) then
            allocate(rows(n,group%count))
            refgrad = 0.0d0
            do point=1,group%count
                j = group%ids(point)
                w = group%weights(point)
                totw = totw + w
                call ffdev_sia_energy_row(sets(i)%top,sets(i)%geo(j),rows(:,point))
                if( point == 1 ) grad = rows(:,point)
                rows(:,point) = rows(:,point) - grad
                refgrad = refgrad + w*rows(:,point)
            end do
            refgrad = refgrad/group%sumw
            do point=1,group%count
                grad = sqrt(group%weights(point))*(rows(:,point)-refgrad)
                call ffdev_sia_add_block(sia,reshape(grad,[1,n]),i,group%ids(point))
            end do
            deallocate(rows)
            cycle
        end if

        ! Explicit derivatives include the reference systems and scale factor.
        need_refs = .true.
        do point=1,group%count
            j = group%ids(point)
            w = group%weights(point)
            associate(g => sets(i)%geo(j))
                if( need_refs ) then
                    refgrad = 0.0d0
                    do k=1,sets(i)%nrefs
                        r = sets(i)%refs(k)
                        call ffdev_sia_energy_row(sets(r)%top,sets(r)%geo(1),grad)
                        refgrad = refgrad+grad
                    end do
                    need_refs = .false.
                end if
                totw = totw+w
                scale = sqrt(w)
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
    end do observations
    call ffdev_sia_report(sia,trim(title),totw,err_item%PrintSIAMatrix,err_item%SIAInfo)
end subroutine energy_sia

end module ffdev_err_energy
