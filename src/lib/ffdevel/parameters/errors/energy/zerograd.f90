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

module ffdev_err_zerograd

use ffdev_constants
use ffdev_variables
use ffdev_errors_dat

!===============================================================================

type, extends(ErrorFceType) :: TypeEFTZeroGrad
    contains
        ! executive methods
        procedure   :: set_title_errfce                 => ffdev_err_zerograd_set_title
        procedure   :: setup_domains_errfce             => ffdev_err_zerograd_setup_domains_errfce
        procedure   :: calc_errfce                      => ffdev_err_zerograd_error
        procedure   :: print_individual_summary_errfce  => ffdev_err_zerograd_summary
        procedure   :: print_sia_summary_errfce         => ffdev_err_zerograd_sia
end type TypeEFTZeroGrad

contains

!===============================================================================
! Subroutine:  ffdev_err_zerograd_set_title
!===============================================================================

subroutine ffdev_err_zerograd_set_title(err_item)

    implicit none
    class(TypeEFTZeroGrad)    :: err_item
    ! --------------------------------------------------------------------------

    err_item%Title = 'ZeroGrad'

end subroutine ffdev_err_zerograd_set_title

!===============================================================================
! Subroutine:  ffdev_err_zerograd_setup_domains_errfce
!===============================================================================

subroutine ffdev_err_zerograd_setup_domains_errfce(err_item)

    implicit none
    class(TypeEFTZeroGrad)     :: err_item
    ! --------------------------------------------------------------------------

    ignored_arg__ = same_type_as(err_item,err_item)
    errors_calc_grad = .true.

end subroutine ffdev_err_zerograd_setup_domains_errfce

! ==============================================================================
! Remove the span of the constrained CV derivatives without changing the MM gradient.
! ==============================================================================

function ffdev_err_zerograd_grms(geo,projection) result(grms)

    use ffdev_geometry_dat
    use ffdev_jacobian

    implicit none
    type(GEOMETRY),intent(in) :: geo
    real(DEVDP)               :: grms
    real(DEVDP),allocatable,optional,intent(out) :: projection(:,:)
    real(DEVDP),allocatable   :: basis(:,:),grad(:)
    integer                   :: i,n,ndim

    ndim = 3*geo%natoms
    if( geo%nrst == 0 ) then
        grms = sqrt(sum(geo%grd**2)/ndim)
        return
    end if

    allocate(basis(ndim,geo%nrst),grad(ndim))
    grad = reshape(geo%grd,[ndim])
    call ffdev_jacobian_cv_basis(geo,basis,n)
    do i=1,n
        grad = grad - dot_product(grad,basis(:,i))*basis(:,i)
    end do
    if( present(projection) ) projection = basis(:,:n)
    grms = sqrt(dot_product(grad,grad)/ndim)

end function ffdev_err_zerograd_grms

! ==============================================================================
! subroutine ffdev_err_zerograd_error
! ==============================================================================

subroutine ffdev_err_zerograd_error(err_item)

    use ffdev_targetset
    use ffdev_targetset_dat
    use ffdev_utils
    use ffdev_geometry

    implicit none
    class(TypeEFTZeroGrad) :: err_item
    ! --------------------------------------------
    integer             :: i,j
    real(DEVDP)         :: grms,totgrms,totw,w
    ! --------------------------------------------------------------------------

    err_item%RepValue = 0.0d0

    totw = 0
    totgrms = 0.0d0
    do i=1,nsets
        if( .not. err_item%is_set_selected(i) ) cycle
        if( sets(i)%top%natoms .le. 1 ) cycle       ! at least two atoms for gradient

        do j=1,sets(i)%ngeos
            w = err_item%get_pts_weight(i,j)
            if( w == 0.0d0 ) cycle
            if( sets(i)%geo(j)%trg_crd_optimized ) cycle
            grms = ffdev_err_zerograd_grms(sets(i)%geo(j))
            totgrms = totgrms + w * grms ** 2
            totw = totw + w
        end do
    end do

    if( totw.gt. 0 ) then
        err_item%RepValue = sqrt(totgrms/totw)
    end if

end subroutine ffdev_err_zerograd_error

! ==============================================================================
! subroutine ffdev_err_zerograd_summary
! ==============================================================================

subroutine ffdev_err_zerograd_summary(err_item)

    use ffdev_targetset_dat
    use ffdev_geometry

    implicit none
    class(TypeEFTZeroGrad) :: err_item
    real(DEVDP)         :: grms,totgrms,totw,w
    integer             :: i,j
    logical             :: printsum

    if( .not. err_item%PrintSummary ) return
    printsum = .false.
    totw = 0
    totgrms = 0.0d0
    do i=1,nsets
        if( .not. err_item%is_set_selected(i) ) cycle
        if( sets(i)%top%natoms .le. 1 ) cycle       ! at least two atoms for gradient

        do j=1,sets(i)%ngeos
            w = err_item%get_pts_weight(i,j)
            if( w == 0.0d0 ) cycle
            if( sets(i)%geo(j)%trg_crd_optimized ) cycle
            grms = ffdev_err_zerograd_grms(sets(i)%geo(j))
            if( .not. printsum ) then
                write(DEV_OUT,*)
                write(DEV_OUT,5)
                write(DEV_OUT,10)
                write(DEV_OUT,20)
                printsum = .true.
            end if
            totgrms = totgrms + w * grms ** 2
            totw = totw + w
            write(DEV_OUT,30) i, j, w, grms
        end do
        if( any(.not. sets(i)%geo(:)%trg_crd_optimized) ) write(DEV_OUT,20)
    end do

    if( printsum ) then
        if( totw .gt. 0 ) then
            totgrms = sqrt(totgrms/totw)
        end if

        write(DEV_OUT,40)  totgrms
        write(DEV_OUT,45)  err_item%Weight*totgrms
    end if

 5 format('# Zero gradient errors')
10 format('# SET  GeoID Weight   GRMS(MM)')
20 format('# --- ------ ------ ----------')
30 format(I5,1X,I6,1X,F6.3,1X,F10.3)
40 format('# Final error (weighted per geometry) =  ',F10.3)
45 format('# Final error (all weights)           =  ',F10.3)

end subroutine ffdev_err_zerograd_summary

subroutine ffdev_err_zerograd_sia(err_item)

    use ffdev_targetset_dat
    use ffdev_sia_dat, only: SIA_TYPE
    use ffdev_sia_core, only: ffdev_sia_init, ffdev_sia_report, ffdev_sia_gradient_block

    implicit none
    class(TypeEFTZeroGrad) :: err_item
    type(SIA_TYPE) :: sia
    real(DEVDP),allocatable :: basis(:,:)
    real(DEVDP) :: grms,totw,w
    integer :: i,j

    call ffdev_sia_init(sia)
    totw = 0
    do i=1,nsets
        if( .not. err_item%is_set_selected(i) ) cycle
        if( sets(i)%top%natoms <= 1 ) cycle
        do j=1,sets(i)%ngeos
            w = err_item%get_pts_weight(i,j)
            if( w == 0.0d0 ) cycle
            associate(g => sets(i)%geo(j))
                if( g%trg_crd_optimized ) cycle
                totw = totw+w
                grms = ffdev_err_zerograd_grms(g,basis)
                call ffdev_sia_gradient_block(sia,sets(i)%top,g,i,j,3*g%natoms,w,basis=basis)
            end associate
        end do
    end do
    call ffdev_sia_report(sia,'ZeroGrad (Cartesian components)',totw, &
                            err_item%PrintSIAMatrix,err_item%SIAInfo)

end subroutine ffdev_err_zerograd_sia

! ------------------------------------------------------------------------------

end module ffdev_err_zerograd


