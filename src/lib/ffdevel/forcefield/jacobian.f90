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

module ffdev_jacobian

use ffdev_constants
use ffdev_variables

contains

! ==============================================================================
! subroutine ffdev_jacobian_calc_all(top,crd,jac)
! ==============================================================================

subroutine ffdev_jacobian_calc_all(top,crd,jac)

    use ffdev_topology_dat

    implicit none
    type(TOPOLOGY)  :: top
    real(DEVDP)     :: crd(:,:)
    real(DEVDP)     :: jac(:,:)
    ! --------------------------------------------
    integer         :: idx
    ! --------------------------------------------------------------------------

    jac(:,:) = 0.0d0

    idx = 0
    call ffdev_jacobian_bonds(top,crd,idx,jac)

    idx = idx + top%nbonds
    call ffdev_jacobian_angles(top,crd,idx,jac)

    idx = idx + top%nangles
    call ffdev_jacobian_dihedrals(top,crd,idx,jac)

end subroutine ffdev_jacobian_calc_all

! ==============================================================================
! subroutine ffdev_jacobian_inverse(jac,ijac)
! ==============================================================================

subroutine ffdev_jacobian_inverse(jac, ijac)

    use ffdev_topology_dat
    use ffdev_utils

    implicit none

    real(DEVDP)                 :: jac(:,:)
    real(DEVDP)                 :: ijac(:,:)

    integer                     :: i, m, n, k, alloc_stat, info, lwork
    real(DEVDP), allocatable    :: a(:,:), u(:,:), vt(:,:), sig(:), sig_plus(:,:)
    real(DEVDP), allocatable    :: temp_mat(:,:), work(:)
    integer, allocatable        :: iwork(:)
    real(DEVDP)                 :: tol, smax

    m = size(jac,1)
    n = size(jac,2)
    k = min(m,n)

    if (size(ijac,1) /= n .or. size(ijac,2) /= m) then
       call ffdev_utils_exit(DEV_ERR,1,'ijac has incorrect dimensions in ffdev_jacobian_inverse!')
    end if

    if (k == 0) return

    allocate(a(m,n), u(m,m), vt(n,n), sig(k), sig_plus(n,m), temp_mat(n,m), &
             iwork(8*k), work(1), stat=alloc_stat)
    if (alloc_stat /= 0) then
       call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate arrays in ffdev_jacobian_inverse!')
    end if

    a = jac
    u = 0.0d0
    vt = 0.0d0
    sig = 0.0d0
    sig_plus = 0.0d0
    work = 0.0d0

    ! workspace query
    lwork = -1
    call dgesdd('A', m, n, a, m, sig, u, m, vt, n, work, lwork, iwork, info)
    if (info .ne. 0) then
       call ffdev_utils_exit(DEV_ERR,1,'Unable to query workspace in ffdev_jacobian_inverse!')
    end if

    lwork = ceiling(work(1))
    deallocate(work)
    allocate(work(lwork), stat=alloc_stat)
    if (alloc_stat .ne. 0) then
       call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate work array in ffdev_jacobian_inverse!')
    end if

    ! recompute with real workspace
    a = jac
    call dgesdd('A', m, n, a, m, sig, u, m, vt, n, work, lwork, iwork, info)
    if (info .ne. 0) then
       call ffdev_utils_exit(DEV_ERR,1,'SVD failed in ffdev_jacobian_inverse!')
    end if

    smax = maxval(sig)
    tol  = epsilon(1.0d0) * max(m,n) * smax

    do i = 1, k
       if (sig(i) .gt. tol) then
          sig_plus(i,i) = 1.0d0 / sig(i)
       else
          sig_plus(i,i) = 0.0d0
       end if
    end do

    ! ijac = V * sig_plus * U^T
    call dgemm('N', 'T', n, m, m, 1.0d0, sig_plus, n, u, m, 0.0d0, temp_mat, n)
    call dgemm('T', 'N', n, m, n, 1.0d0, vt, n, temp_mat, n, 0.0d0, ijac, n)

    deallocate(a, u, vt, sig, sig_plus, temp_mat, work, iwork)

end subroutine ffdev_jacobian_inverse

! ==============================================================================
! subroutine ffdev_jacobian_get_ihess(ijac,hess,ihess)
! ==============================================================================

subroutine ffdev_jacobian_get_ihess(ijac,hess,ihess)

    use ffdev_topology_dat
    use ffdev_utils

    implicit none
    real(DEVDP)             :: ijac(:,:)
    real(DEVDP)             :: hess(:,:,:,:)
    real(DEVDP)             :: ihess(:,:)
    ! --------------------------------------------
    integer                 :: m,n,k,l,q,w,alloc_stat
    real(DEVDP),allocatable :: temp_mat(:,:)
    ! --------------------------------------------------------------------------

    if( size(hess,1) /= 3 .or. size(hess,3) /= 3 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Expected three Cartesian components in ffdev_jacobian_get_ihess!')
    end if

    m = size(hess,2)*3   ! Cartesian coordinates
    n = size(hess,4)*3
    k = size(ijac,1)     ! Internal coordinates
    l = size(ijac,2)
    q = size(ihess,1)
    w = size(ihess,2)

    if( m /= n .or. l /= m .or. q /= k .or. w /= k ) then
        call ffdev_utils_exit(DEV_ERR,1,'Incompatible matrix dimensions in ffdev_jacobian_get_ihess!')
    end if
    if( m == 0 .or. k == 0 ) then
        ihess(:,:) = 0.0d0
        return
    end if

    allocate(temp_mat(m,k), stat = alloc_stat)
    if( alloc_stat .ne. 0) then
       call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate arrays I in ffdev_jacobian_get_ihess!')
    end if

    ! Project the Cartesian Hessian as ijac * H * transpose(ijac).
    ! This is the internal-coordinate Hessian at a stationary geometry.
    CALL dgemm('N', 'T', m, k, n, 1.0d0, hess, m, ijac, k, 0.0d0, temp_mat, m)
    CALL dgemm('N', 'N', k, k, m, 1.0d0, ijac, k, temp_mat, m, 0.0d0, ihess, k)

    deallocate(temp_mat)

end subroutine ffdev_jacobian_get_ihess

! ==============================================================================
! subroutine ffdev_jacobian_bonds
! ==============================================================================

subroutine ffdev_jacobian_bonds(top,crd,idx,jac)

    use ffdev_topology_dat

    implicit none
    type(TOPOLOGY)  :: top
    real(DEVDP)     :: crd(:,:)
    integer         :: idx
    real(DEVDP)     :: jac(:,:)
    ! --------------------------------------------
    integer         :: ib,i,j
    ! --------------------------------------------------------------------------

    ! bonds
    do ib=1,top%nbonds

        ! for each bond
        i  = top%bonds(ib)%ai
        j  = top%bonds(ib)%aj

        ! calculate gradient
        call ffdev_jacobian_bond(crd,i,j,jac(:,idx+ib))
    end do

end subroutine ffdev_jacobian_bonds

! ------------------------------------------------------------------------------

subroutine ffdev_jacobian_bond(crd,i,j,jac)

    implicit none
    real(DEVDP),intent(in) :: crd(:,:)
    integer,intent(in)     :: i,j
    real(DEVDP)            :: jac(:)
    real(DEVDP)     :: rij(3),b
    ! --------------------------------------------------------------------------

    ! bonds

    rij(:) = crd(:,j) - crd(:,i)
    b = norm2(rij)
    if( b == 0.0d0 ) return
    jac(j*3-2:j*3) =  rij/b
    jac(i*3-2:i*3) = -rij/b

end subroutine ffdev_jacobian_bond

! ==============================================================================
! subroutine ffdev_jacobian_angles
! ==============================================================================

subroutine ffdev_jacobian_angles(top,crd,idx,jac)

    use ffdev_topology_dat

    implicit none
    type(TOPOLOGY)  :: top
    real(DEVDP)     :: crd(:,:)
    integer         :: idx
    real(DEVDP)     :: jac(:,:)
    ! --------------------------------------------
    integer         :: ia,i,j,k

    do ia=1,top%nangles

        i = top%angles(ia)%ai
        j = top%angles(ia)%aj
        k = top%angles(ia)%ak
        call ffdev_jacobian_angle(crd,i,j,k,jac(:,idx+ia))
    end do

end subroutine ffdev_jacobian_angles

! ------------------------------------------------------------------------------

subroutine ffdev_jacobian_angle(crd,i,j,k,jac)

    use ffdev_utils, only: vcross
    implicit none
    real(DEVDP),intent(in) :: crd(:,:)
    integer,intent(in)     :: i,j,k
    real(DEVDP)            :: jac(:)
    real(DEVDP)     :: bji,bjk,bnormal
    real(DEVDP)     :: rji(3),rjk(3),normal(3),di(3),dk(3)
    ! --------------------------------------------------------------------------

    rji = crd(:,i) - crd(:,j)
    rjk = crd(:,k) - crd(:,j)
    bji = norm2(rji)
    bjk = norm2(rjk)
    normal = vcross(rji,rjk)
    bnormal = norm2(normal)

    ! The unsigned angle has no unique derivative at a collinear geometry.
    di = 0.0d0
    dk = 0.0d0
    if( bnormal > 0.0d0 ) then
        normal = normal / bnormal
        di = vcross(rji/bji,normal) / bji
        dk = vcross(normal,rjk/bjk) / bjk
    end if

    jac(i*3-2:i*3) = di
    jac(j*3-2:j*3) = -di - dk
    jac(k*3-2:k*3) = dk

end subroutine ffdev_jacobian_angle

! ==============================================================================
! subroutine ffdev_jacobian_dihedrals
! ==============================================================================

subroutine ffdev_jacobian_dihedrals(top,crd,idx,jac)

    use ffdev_topology_dat

    implicit none
    type(TOPOLOGY)  :: top
    real(DEVDP)     :: crd(:,:)
    integer         :: idx
    real(DEVDP)     :: jac(:,:)
    ! --------------------------------------------
    integer         :: ip,i,j,k,l

    do ip=1,top%ndihedrals

        i = top%dihedrals(ip)%ai
        j = top%dihedrals(ip)%aj
        k = top%dihedrals(ip)%ak
        l = top%dihedrals(ip)%al
        call ffdev_jacobian_dihedral(crd,i,j,k,l,jac(:,idx+ip))
    end do

end subroutine ffdev_jacobian_dihedrals

! ------------------------------------------------------------------------------

subroutine ffdev_jacobian_dihedral(crd,i,j,k,l,jac)

    use ffdev_utils, only: vcross
    implicit none
    real(DEVDP),intent(in) :: crd(:,:)
    integer,intent(in)     :: i,j,k,l
    real(DEVDP)            :: jac(:)
    real(DEVDP)     :: gnorm,anorm,bnorm,fg,hg
    real(DEVDP)     :: f(3),g(3),h(3),a(3),b(3)
    real(DEVDP)     :: di(3),dj(3),dk(3),dl(3)
    ! --------------------------------------------------------------------------

    f = crd(:,i) - crd(:,j)
    g = crd(:,j) - crd(:,k)
    h = crd(:,l) - crd(:,k)
    gnorm = norm2(g)

    a = vcross(f,g)
    b = vcross(h,g)
    anorm = norm2(a)
    bnorm = norm2(b)
    ! A torsion is undefined if either plane collapses. Give it a zero column.
    if( anorm == 0.0d0 .or. bnorm == 0.0d0 ) then
        jac(:) = 0.0d0
        return
    end if

    ! Derivatives of the signed torsion in ffdev_gradient_dihedrals.
    di = -(a/anorm) * (gnorm/anorm)
    dl =  (b/bnorm) * (gnorm/bnorm)
    g = g / gnorm
    fg = dot_product(f,g) / gnorm
    hg = dot_product(h,g) / gnorm
    dj = -(1.0d0 + fg)*di - hg*dl
    dk = fg*di + (hg - 1.0d0)*dl

    jac(i*3-2:i*3) = di
    jac(j*3-2:j*3) = dj
    jac(k*3-2:k*3) = dk
    jac(l*3-2:l*3) = dl

end subroutine ffdev_jacobian_dihedral

! ------------------------------------------------------------------------------

end module ffdev_jacobian
