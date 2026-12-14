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

module ffdev_err_zgrad

use ffdev_constants
use ffdev_variables
use ffdev_errors_dat

!===============================================================================

type, extends(ErrorFceType) :: TypeEFTZGrad
    contains
        ! executive methods
        procedure   :: set_title_errfce                 => ffdev_err_zgrad_set_title
        procedure   :: setup_domains_errfce             => ffdev_err_zgrad_setup_domains_errfce
        procedure   :: calc_errfce                      => ffdev_err_zgrad_error
        procedure   :: print_individual_summary_errfce  => ffdev_err_zgrad_summary
end type TypeEFTZGrad

contains

!===============================================================================
! Subroutine:  ffdev_err_zgrad_set_title
!===============================================================================

subroutine ffdev_err_zgrad_set_title(err_item)

    implicit none
    class(TypeEFTZGrad)    :: err_item
    ! --------------------------------------------------------------------------

    err_item%Title = 'ZGrad'

end subroutine ffdev_err_zgrad_set_title

!===============================================================================
! Subroutine:  ffdev_err_zgrad_setup_domains_errfce
!===============================================================================

subroutine ffdev_err_zgrad_setup_domains_errfce(err_item,opterr)

    implicit none
    class(TypeEFTZGrad)     :: err_item
    logical                 :: opterr
    ! --------------------------------------------------------------------------

    errors_calc_grad  = err_item%Enabled

    if( .not. opterr ) then
        errors_calc_grad  = errors_calc_grad .or. err_item%PrintSummary
    end if

end subroutine ffdev_err_zgrad_setup_domains_errfce

! ==============================================================================
! Remove the span of the constrained CV derivatives without changing the MM gradient.
! ==============================================================================

function ffdev_err_zgrad_grms(geo) result(grms)

    use ffdev_geometry_dat
    use ffdev_jacobian
    use ffdev_utils, only: ffdev_utils_exit

    implicit none
    type(GEOMETRY),intent(in) :: geo
    real(DEVDP)               :: grms
    real(DEVDP),allocatable   :: basis(:,:),grad(:)
    real(DEVDP)               :: length
    integer                   :: i,j,n,pass,ndim

    ndim = 3*geo%natoms
    if( geo%nrst == 0 ) then
        grms = sqrt(sum(geo%grd**2)/ndim)
        return
    end if

    allocate(basis(ndim,geo%nrst),grad(ndim))
    grad = reshape(geo%grd,[ndim])
    n = 0
    do i=1,geo%nrst
        associate(ai => geo%rst(i)%ai, v => basis(:,n+1))
            v = 0.0d0
            select case(geo%rst(i)%cvtype)
                case('B')
                    call ffdev_jacobian_bond(geo%crd,ai(1),ai(2),v)
                case('A')
                    call ffdev_jacobian_angle(geo%crd,ai(1),ai(2),ai(3),v)
                case('D')
                    call ffdev_jacobian_dihedral(geo%crd,ai(1),ai(2),ai(3),ai(4),v)
                case default
                    call ffdev_utils_exit(DEV_ERR,1,'Unsupported CV in ffdev_err_zgrad_grms!')
            end select

            ! Reorthogonalize overlapping constraints and skip redundant directions.
            length = norm2(v)
            do pass=1,2
                do j=1,n
                    v = v - dot_product(v,basis(:,j))*basis(:,j)
                end do
            end do
            if( norm2(v) <= sqrt(epsilon(length))*length ) cycle
            v = v/norm2(v)
            grad = grad - dot_product(grad,v)*v
            n = n + 1
        end associate
    end do
    grms = sqrt(dot_product(grad,grad)/ndim)

end function ffdev_err_zgrad_grms

! ==============================================================================
! subroutine ffdev_err_zgrad_error
! ==============================================================================

subroutine ffdev_err_zgrad_error(err_item,opterr)

    use ffdev_targetset
    use ffdev_targetset_dat
    use ffdev_utils
    use ffdev_geometry

    implicit none
    class(TypeEFTZGrad) :: err_item
    logical             :: opterr
    ! --------------------------------------------
    integer             :: i,j
    real(DEVDP)         :: grms,totgrms,nele
    ! --------------------------------------------------------------------------

    err_item%RepValue = 0.0d0
    if( .not. err_item%Enabled ) then
        if( opterr ) return
    end if

    nele = 0
    totgrms = 0.0d0
    do i=1,nsets
        if( sets(i)%top%natoms .le. 1 ) cycle       ! at least two atoms for gradient

        do j=1,sets(i)%ngeos
            if( sets(i)%geo(j)%trg_crd_optimized ) cycle
            grms = ffdev_err_zgrad_grms(sets(i)%geo(j))
            totgrms = totgrms + sets(i)%geo(j)%weight * grms ** 2
            nele = nele + 1
        end do
    end do

    if( nele.gt. 0 ) then
        err_item%RepValue = sqrt(totgrms/nele)
    end if

end subroutine ffdev_err_zgrad_error

! ==============================================================================
! subroutine ffdev_err_zgrad_summary
! ==============================================================================

subroutine ffdev_err_zgrad_summary(err_item)

    use ffdev_targetset_dat
    use ffdev_geometry

    implicit none
    class(TypeEFTZGrad) :: err_item
    ! --------------------------------------------
    real(DEVDP)         :: grms,totgrms,totw
    integer             :: i,j
    logical             :: printsum
    ! --------------------------------------------------------------------------

    if( .not. err_item%PrintSummary ) return

    printsum = .false.
    totw = 0
    totgrms = 0.0d0
    do i=1,nsets
        if( sets(i)%top%natoms .le. 1 ) cycle       ! at least two atoms for gradient

        do j=1,sets(i)%ngeos
            if( sets(i)%geo(j)%trg_crd_optimized ) cycle
            if( .not. printsum ) then
                write(DEV_OUT,*)
                write(DEV_OUT,5)
                write(DEV_OUT,10)
                write(DEV_OUT,20)
                printsum = .true.
            end if
            grms = ffdev_err_zgrad_grms(sets(i)%geo(j))
            totgrms = totgrms + sets(i)%geo(j)%weight * grms ** 2
            totw = totw + sets(i)%geo(j)%weight
            write(DEV_OUT,30) i, j, sets(i)%geo(j)%weight, grms
        end do
        if( any(.not. sets(i)%geo(:)%trg_crd_optimized) ) write(DEV_OUT,20)
    end do

    if( .not. printsum ) return
    if( totw .gt. 0 ) then
        totgrms = sqrt(totgrms/totw)
    end if

    write(DEV_OUT,40)  totgrms
    write(DEV_OUT,45)  err_item%Weight*totgrms

 5 format('# Zero gradient errors')
10 format('# SET  GeoID Weight   GRMS(MM)')
20 format('# --- ------ ------ ----------')
30 format(I5,1X,I6,1X,F6.3,1X,F10.3)
40 format('# Final error (weighted per geometry) =  ',F10.3)
45 format('# Final error (all weights)           =  ',F10.3)

end subroutine ffdev_err_zgrad_summary

! ------------------------------------------------------------------------------

end module ffdev_err_zgrad


