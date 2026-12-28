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

module ffdev_err_cvpgrad

use ffdev_constants
use ffdev_variables
use ffdev_errors_dat
use ffdev_sia_dat, only: SIA_TYPE, SIA_BLOCK
use ffdev_sia_core, only: ffdev_sia_init, ffdev_sia_report, ffdev_sia_gradient_block

!===============================================================================

type, extends(ErrorFceType) :: TypeEFTCVpGrad
    logical :: generalized = .false.
    contains
        ! executive methods
        procedure   :: load_errfce                      => ffdev_err_cvpgrad_ctrl
        procedure   :: set_title_errfce                 => ffdev_err_cvpgrad_set_title
        procedure   :: setup_domains_errfce             => ffdev_err_cvpgrad_setup_domains_errfce
        procedure   :: calc_errfce                      => ffdev_err_cvpgrad_error
        procedure   :: print_individual_summary_errfce  => ffdev_err_cvpgrad_summary
        procedure   :: print_sia_summary_errfce         => ffdev_err_cvpgrad_sia
end type TypeEFTCVpGrad

contains

!===============================================================================

subroutine ffdev_err_cvpgrad_ctrl(err_item,fin)

    use prmfile
    use ffdev_utils, only: ffdev_utils_exit

    implicit none
    class(TypeEFTCVpGrad)       :: err_item
    type(PRMFILE_TYPE)          :: fin
    character(PRMFILE_MAX_PATH) :: projection

    call err_item%ErrorFceType%load_errfce(fin)
    if( prmfile_get_string_by_key(fin,'projection',projection) ) then
        select case(trim(projection))
            case('cartesian')
                err_item%generalized = .false.
            case('generalized')
                err_item%generalized = .true.
            case default
                call ffdev_utils_exit(DEV_ERR,1,'CVpGrad projection must be cartesian or generalized!')
        end select
        write(DEV_OUT,10) trim(projection)
    else
        err_item%generalized = .false.
        write(DEV_OUT,10) 'cartesian',' (default)'
    end if

 10 format('CV projection (projection)             = ',A12,A)

end subroutine ffdev_err_cvpgrad_ctrl

!===============================================================================
! Subroutine:  ffdev_err_cvpgrad_set_title
!===============================================================================

subroutine ffdev_err_cvpgrad_set_title(err_item)

    implicit none
    class(TypeEFTCVpGrad)    :: err_item
    ! --------------------------------------------------------------------------

    err_item%Title = 'CVpGrad'

end subroutine ffdev_err_cvpgrad_set_title

!===============================================================================
! Subroutine:  ffdev_err_cvpgrad_setup_domains_errfce
!===============================================================================

subroutine ffdev_err_cvpgrad_setup_domains_errfce(err_item)

    implicit none
    class(TypeEFTCVpGrad)     :: err_item
    ! --------------------------------------------------------------------------

    ignored_arg__ = same_type_as(err_item,err_item)
    errors_calc_grad = .true.

end subroutine ffdev_err_cvpgrad_setup_domains_errfce

! ==============================================================================
! At a non-optimized geometry both gradients refer to the same Cartesian frame.
! Compare signed components in the CV basis, retaining ZGrad's 3N normalization.
! ==============================================================================

subroutine ffdev_err_cvpgrad_project(geo,mm_rms,qm_rms,diff_rms,n,transform)

    use ffdev_geometry_dat, only: GEOMETRY
    use ffdev_jacobian, only: ffdev_jacobian_cv_basis

    implicit none
    type(GEOMETRY),intent(in) :: geo
    real(DEVDP),intent(out)   :: mm_rms,qm_rms,diff_rms
    integer,intent(out)       :: n
    real(DEVDP),allocatable,optional,intent(out) :: transform(:,:)
    real(DEVDP),allocatable   :: basis(:,:)
    real(DEVDP)               :: mm(geo%nrst),qm(geo%nrst)
    integer                   :: ndim

    ndim = 3*geo%natoms
    allocate(basis(ndim,geo%nrst))
    call ffdev_jacobian_cv_basis(geo,basis,n)

    if( present(transform) ) transform = transpose(basis(:,:n))
    mm(:n) = matmul(reshape(geo%grd,[ndim]),basis(:,:n))
    qm(:n) = matmul(reshape(geo%trg_grd,[ndim]),basis(:,:n))
    mm_rms = sqrt(sum(mm(:n)**2)/ndim)
    qm_rms = sqrt(sum(qm(:n)**2)/ndim)
    diff_rms = sqrt(sum((mm(:n)-qm(:n))**2)/ndim)

end subroutine ffdev_err_cvpgrad_project

! ==============================================================================

! The Jacobian has one Cartesian derivative column per CV. Its pseudoinverse gives
! minimum-norm CV derivatives, including for redundant constraints.
subroutine ffdev_err_cvpgrad_inverse(crd,rst,ijac,valid)

    use ffdev_geometry_dat, only: RESTRAINT
    use ffdev_jacobian, only: ffdev_jacobian_cv_column,ffdev_jacobian_inverse

    implicit none
    real(DEVDP),intent(in)     :: crd(:,:)
    type(RESTRAINT),intent(in) :: rst(:)
    real(DEVDP),intent(out)    :: ijac(:,:)
    logical,intent(out)        :: valid
    real(DEVDP),allocatable    :: jac(:,:)
    integer                    :: i

    valid = .false.
    allocate(jac(size(crd),size(rst)))
    do i=1,size(rst)
        call ffdev_jacobian_cv_column(crd,rst(i),jac(:,i))
        ! An undefined CV (e.g. a collapsed torsion) cannot be compared.
        if( all(jac(:,i) == 0.0d0) ) return
    end do
    call ffdev_jacobian_inverse(jac,ijac,sqrt(epsilon(1.0d0)))
    valid = .true.

end subroutine ffdev_err_cvpgrad_inverse

! ==============================================================================

subroutine ffdev_err_cvpgrad_generalized(geo,mm,valid,transform)

    use ffdev_geometry_dat, only: GEOMETRY

    implicit none
    type(GEOMETRY),intent(inout) :: geo
    real(DEVDP),intent(out)      :: mm(:)
    logical,intent(out)          :: valid
    real(DEVDP),allocatable,optional,intent(out) :: transform(:,:)
    real(DEVDP),allocatable      :: ijac(:,:)
    integer                      :: ndim

    ndim = 3*geo%natoms
    ! Target coordinates, gradients and CV definitions are fixed during fitting.
    if( .not. associated(geo%trg_cv_grad) ) then
        allocate(geo%trg_cv_ijac(geo%nrst,ndim))
        call ffdev_err_cvpgrad_inverse(geo%trg_crd,geo%rst,geo%trg_cv_ijac,valid)
        if( .not. valid ) then
            deallocate(geo%trg_cv_ijac)
            return
        end if
        allocate(geo%trg_cv_grad(geo%nrst))
        geo%trg_cv_grad = matmul(geo%trg_cv_ijac,reshape(geo%trg_grd,[ndim]))
    end if

    valid = .true.
    if( all(geo%crd == geo%trg_crd) ) then
        if( present(transform) ) transform = geo%trg_cv_ijac
        mm = matmul(geo%trg_cv_ijac,reshape(geo%grd,[ndim]))
    else
        allocate(ijac(geo%nrst,ndim))
        call ffdev_err_cvpgrad_inverse(geo%crd,geo%rst,ijac,valid)
        if( .not. valid ) return
        mm = matmul(ijac,reshape(geo%grd,[ndim]))
        if( present(transform) ) call move_alloc(ijac,transform)
    end if

end subroutine ffdev_err_cvpgrad_generalized

! ==============================================================================
! subroutine ffdev_err_cvpgrad_print_cvs
! Print generalized gradients mm and target values for geo (iset,igeo) with effective weight w.
! ==============================================================================

subroutine ffdev_err_cvpgrad_print_cvs(geo,iset,igeo,mm,w)

    use ffdev_geometry, only: GEOMETRY,ffdev_geometry_get_dihedral_deviation
    use ffdev_restraints, only: ffdev_restraints_cv_value

    implicit none
    type(GEOMETRY),intent(in) :: geo
    integer,intent(in)        :: iset,igeo
    real(DEVDP),intent(in)    :: mm(:),w
    real(DEVDP)               :: xqm,xmm,delta,scale
    integer                   :: k

    do k=1,geo%nrst
        associate(rst => geo%rst(k),qm => geo%trg_cv_grad(k))
            xqm = ffdev_restraints_cv_value(geo%trg_crd,rst)
            xmm = ffdev_restraints_cv_value(geo%crd,rst)
            delta = xmm-xqm
            if( rst%cvtype == 'D' ) delta = ffdev_geometry_get_dihedral_deviation(xmm,xqm)
            scale = merge(1.0d0,DEV_R2D,rst%cvtype == 'B')
            write(DEV_OUT,10) iset,igeo,w,k,trim(rst%cvtype), &
                              xqm*scale,xmm*scale,delta*scale,qm,mm(k),mm(k)-qm
        end associate
    end do

 10 format(I5,1X,I6,1X,F8.4,1X,I4,1X,A4,3(1X,F11.5),3(1X,F14.7))

end subroutine ffdev_err_cvpgrad_print_cvs

! ==============================================================================

subroutine ffdev_err_cvpgrad_error(err_item)

    implicit none
    class(TypeEFTCVpGrad) :: err_item

    real(DEVDP)           :: value

    call ffdev_err_cvpgrad_evaluate(err_item,value,.false.)
    err_item%RepValue = value

end subroutine ffdev_err_cvpgrad_error

! ==============================================================================

subroutine ffdev_err_cvpgrad_summary(err_item)

    implicit none
    class(TypeEFTCVpGrad) :: err_item
    real(DEVDP)           :: value

    if( .not. err_item%PrintSummary ) return
    call ffdev_err_cvpgrad_evaluate(err_item,value,.true.)

end subroutine ffdev_err_cvpgrad_summary

subroutine ffdev_err_cvpgrad_sia(err_item)

    implicit none
    class(TypeEFTCVpGrad) :: err_item
    real(DEVDP)           :: value

    call ffdev_err_cvpgrad_evaluate(err_item,value,.false.,.true.)

end subroutine ffdev_err_cvpgrad_sia

! ==============================================================================
! subroutine ffdev_err_cvpgrad_evaluate
!
! Compute the selected gradient error value for err_item. Print rows when
! printsum is true and populate err_item%SIAInfo when analyze is true.
! ==============================================================================

subroutine ffdev_err_cvpgrad_evaluate(err_item,value,printsum,analyze)

    use ffdev_targetset_dat, only: sets,nsets

    implicit none
    class(TypeEFTCVpGrad),intent(inout) :: err_item
    real(DEVDP),intent(out)             :: value
    logical,intent(in)                  :: printsum
    logical,optional,intent(in)         :: analyze
    ! -------------------------------------------
    logical :: generalized
    type(SIA_TYPE) :: sia
    real(DEVDP),allocatable :: transform(:,:)
    logical :: do_sia,valid
    integer :: denom
    integer                 :: i,j,n,missing,failed,undefined
    real(DEVDP)             :: mm,qm,diff,w,totw

    ! --------------------------------------------------------------------------

    generalized = err_item%generalized
    value = 0.0d0
    do_sia = .false.
    if( present(analyze) ) do_sia = analyze
    if( do_sia ) call ffdev_sia_init(sia)
    totw = 0.0d0
    missing = 0
    failed = 0
    undefined = 0
    if( printsum ) then
        write(DEV_OUT,*)
        if( generalized ) then
            write(DEV_OUT,60)
            write(DEV_OUT,65)
            write(DEV_OUT,70)
        else
            write(DEV_OUT,5)
            write(DEV_OUT,10)
            write(DEV_OUT,20)
        end if
    end if

    do i=1,nsets
        if( .not. err_item%is_set_selected(i) ) cycle
        if( sets(i)%top%natoms <= 1 ) cycle
        do j=1,sets(i)%ngeos
            associate(geo => sets(i)%geo(j))
                w = err_item%get_pts_weight(i,j)
                if( w == 0.0d0 ) cycle
                if( geo%nrst <= 0 ) cycle
                if( .not. generalized .and. geo%trg_crd_optimized ) cycle
                if( generalized .and. geo%trg_crd_optfailed ) then
                    failed = failed + 1
                    cycle
                end if
                if( .not. geo%trg_grd_loaded .or. (generalized .and. .not. geo%trg_crd_loaded) ) then
                    missing = missing + 1
                    cycle
                end if
                if( generalized ) then
                    block
                        real(DEVDP) :: cvmm(geo%nrst)

                        if( do_sia ) then
                            call ffdev_err_cvpgrad_generalized(geo,cvmm,valid,transform)
                            denom = geo%nrst
                        else
                            call ffdev_err_cvpgrad_generalized(geo,cvmm,valid)
                        end if
                        if( .not. valid ) then
                            undefined = undefined + 1
                            cycle
                        end if
                        diff = sqrt(sum((cvmm-geo%trg_cv_grad)**2)/geo%nrst)
                        if( printsum ) call ffdev_err_cvpgrad_print_cvs(geo,i,j,cvmm,w)
                    end block
                else
                    if( do_sia ) then
                        call ffdev_err_cvpgrad_project(geo,mm,qm,diff,n,transform)
                        denom = 3*geo%natoms
                    else
                        call ffdev_err_cvpgrad_project(geo,mm,qm,diff,n)
                    end if
                    if( n == 0 ) cycle
                    if( printsum ) write(DEV_OUT,30) i,j,w,n,mm,qm,diff
                end if
                if( do_sia ) call ffdev_sia_gradient_block(sia,sets(i)%top,geo,i,j,denom,w,transform=transform)
                value = value + w*diff**2
                totw = totw + w
            end associate
        end do
    end do

    if( totw > 0 ) value = sqrt(value/totw)
    if( printsum ) then
        if( .not. generalized ) write(DEV_OUT,20)
        if( failed > 0 ) write(DEV_OUT,75) failed
        if( undefined > 0 ) write(DEV_OUT,80) undefined
        if( missing > 0 ) then
            if( generalized ) then
                write(DEV_OUT,85) missing
            else
                write(DEV_OUT,40) missing
            end if
        end if
        if( totw == 0 ) write(DEV_OUT,45)
        write(DEV_OUT,50) value
    end if

    if( do_sia ) then
        if( generalized ) then
            call ffdev_sia_report(sia,'CVpGrad (generalized CVs)',totw, &
                                      err_item%PrintSIAMatrix,err_item%SIAInfo)
        else
            call ffdev_sia_report(sia,'CVpGrad (Cartesian CV basis)',totw, &
                                      err_item%PrintSIAMatrix,err_item%SIAInfo)
        end if
    end if

 5 format('# CV projected gradient errors')
10 format('# SET  GeoID   Weight Rank     GRMS(MM)     GRMS(QM)   GRMS(MM-QM)')
20 format('# --- ------ -------- ---- ------------ ------------ -------------')
30 format(I5,1X,I6,1X,F8.4,1X,I4,2(1X,F12.6),1X,F13.6)
40 format('# Constrained geometries skipped for missing QM gradients = ',I0)
45 format('# No eligible geometries for CVpGrad.')
50 format('# Final error (weighted per geometry) = ',F12.6)

 60 format('# Generalized CV gradients (MM - QM)')
 65 format('# CVs in Angstrom or degrees. Gradients in kcal/mol per Angstrom or radian.')
 70 format('# SET  GeoID   Weight   CV Type      CV(QM)      CV(MM)       Delta       Grad(QM)       Grad(MM)          Error')
 75 format('# Geometries skipped for failed MM optimization = ',I0)
 80 format('# Geometries skipped for undefined CV derivatives = ',I0)
 85 format('# Constrained geometries skipped for missing QM data = ',I0)

end subroutine ffdev_err_cvpgrad_evaluate

end module ffdev_err_cvpgrad
