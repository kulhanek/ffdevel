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

module ffdev_constraint_space

use ffdev_geoopt_dat
use ffdev_geometry, only: GEOMETRY,ffdev_geometry_get_dihedral_deviation
use ffdev_constraints, only: ffdev_constraints_eval
use ieee_arithmetic

implicit none
private
public :: CV_SPACE,RESTORE_STATS,ffdev_space_init,ffdev_space_factor,ffdev_space_project
public :: ffdev_space_multipliers,ffdev_space_correction,ffdev_constraints_restore,ffdev_max_atom_step

type CV_SPACE
    ! Native residual and Jacobian. SVD factors belong to jac * diag(scale).
    real(DEVDP),allocatable :: c(:),jac(:,:),scale(:),u(:,:),sig(:),vt(:,:)
    real(DEVDP),allocatable :: a(:,:),work(:)
    integer,allocatable     :: iwork(:)
    integer                 :: rank
    real(DEVDP)             :: eta
end type CV_SPACE

type RESTORE_STATS
    integer :: cvs = 0,svds = 0,corrections = 0,backtracks = 0
end type RESTORE_STATS

contains

! ==============================================================================
! subroutine ffdev_space_init
! ==============================================================================

subroutine ffdev_space_init(space,n,scale)

    type(CV_SPACE),intent(out) :: space
    integer,intent(in)         :: n
    real(DEVDP),intent(in)     :: scale(:)
    ! --------------------------------------------
    integer                    :: m,k
    ! --------------------------------------------------------------------------

    m = size(scale)
    k = min(m,n)
    space%scale = scale
    allocate(space%c(m),space%jac(n,m),space%a(n,m),space%u(n,k),space%vt(k,m),space%sig(k),space%iwork(8*k))
    space%rank = 0

end subroutine ffdev_space_init

! ==============================================================================
! subroutine ffdev_space_factor
! ==============================================================================

subroutine ffdev_space_factor(space,reason)

    type(CV_SPACE)  :: space
    character(*)    :: reason
    ! --------------------------------------------
    integer         :: n,m,k,i,info
    real(DEVDP)     :: query(1),tol
    ! --------------------------------------------------------------------------

    n = size(space%jac,1)
    m = size(space%jac,2)
    k = min(m,n)
    space%rank = 0
    reason = 'Zero constraint rank'
    if( k == 0 ) return
    do i=1,m
        space%a(:,i) = space%jac(:,i)*space%scale(i)
    end do
    reason = 'Nonfinite scaled Jacobian'
    if( .not. all(ieee_is_finite(space%a)) ) return
    reason = 'Constraint SVD failed'
    associate(a => space%a,s => space%sig,u => space%u,vt => space%vt)
        if( .not. allocated(space%work) ) then
            call dgesdd('S',n,m,a,n,s,u,n,vt,k,query,-1,space%iwork,info)
            if( info /= 0 ) return
            allocate(space%work(ceiling(query(1))))
        end if
        call dgesdd('S',n,m,a,n,s,u,n,vt,k,space%work,size(space%work),space%iwork,info)
        if( info /= 0 ) return
        if( .not. all(ieee_is_finite(s)) ) return
        tol = max(ProjRcond,epsilon(1.0d0)*max(m,n))*s(1)
        space%rank = count(s > tol)
    end associate
    reason = 'Zero constraint rank'
    if( space%rank > 0 ) reason = ''

end subroutine ffdev_space_factor

! ==============================================================================
! subroutine ffdev_space_project
! ==============================================================================

subroutine ffdev_space_project(space,v)

    type(CV_SPACE),intent(in) :: space
    real(DEVDP),intent(inout) :: v(:)
    ! --------------------------------------------
    real(DEVDP)               :: coefficients(space%rank)
    integer                   :: i
    ! --------------------------------------------------------------------------

    do i=1,space%rank
        coefficients(i) = dot_product(space%u(:,i),v)
    end do
    do i=1,space%rank
        v = v - coefficients(i)*space%u(:,i)
    end do

end subroutine ffdev_space_project

! ==============================================================================
! subroutine ffdev_space_correction
! ==============================================================================

subroutine ffdev_space_correction(space,residual,step)

    type(CV_SPACE),intent(in) :: space
    real(DEVDP),intent(in)    :: residual(:)
    real(DEVDP),intent(out)   :: step(:)
    ! --------------------------------------------------------------------------

    associate(r => space%rank)
        step = -matmul(space%u(:,:r),matmul(space%vt(:r,:),space%scale*residual)/space%sig(:r))
    end associate

end subroutine ffdev_space_correction

! ==============================================================================
! subroutine ffdev_space_multipliers
! ==============================================================================

subroutine ffdev_space_multipliers(space,gradient,lambda)

    type(CV_SPACE),intent(in) :: space
    real(DEVDP),intent(in)    :: gradient(:)
    real(DEVDP),intent(out)   :: lambda(:)
    ! --------------------------------------------------------------------------

    associate(r => space%rank)
        lambda = -space%scale*matmul(transpose(space%vt(:r,:)), &
                                     matmul(transpose(space%u(:,:r)),gradient)/space%sig(:r))
    end associate

end subroutine ffdev_space_multipliers

! ==============================================================================
! function ffdev_max_atom_step
! ==============================================================================

real(DEVDP) function ffdev_max_atom_step(step) result(largest)

    real(DEVDP),intent(in) :: step(:)
    ! --------------------------------------------
    integer                :: i
    ! --------------------------------------------------------------------------

    largest = 0.0d0
    do i=1,size(step),3
        largest = max(largest,norm2(step(i:i+2)))
    end do

end function ffdev_max_atom_step

! ==============================================================================
! subroutine ffdev_constraints_restore
! Only the trial geometry is modified. On success space holds its final factors.
! ==============================================================================

subroutine ffdev_constraints_restore(geo,space,stats,reason,initial,tolerance)

    type(GEOMETRY)          :: geo
    type(CV_SPACE)          :: space
    type(RESTORE_STATS)     :: stats
    character(*)            :: reason
    logical,intent(in)      :: initial
    real(DEVDP),optional    :: tolerance
    ! --------------------------------------------
    integer                 :: iter,ls,i,j,branch
    real(DEVDP)             :: goal,merit,next,slope,beta,cap,delta
    real(DEVDP)             :: base(3,geo%natoms),step(3*geo%natoms),residual(geo%nrst),linear(geo%nrst)
    logical                 :: accepted,cut(geo%nrst)
    ! --------------------------------------------------------------------------

    goal = ProjRestoreTol
    if( present(tolerance) ) goal = min(goal,tolerance)
    call evaluate_cv()
    if( reason /= '' ) return
    if( initial ) then
        do i=1,geo%nrst
            do j=1,i-1
                associate(a => geo%rst(i),b => geo%rst(j))
                    if( a%cvtype /= b%cvtype ) cycle
                    if( .not. (all(a%ai == b%ai) .or. all(a%ai == b%ai(size(b%ai):1:-1))) ) cycle
                    delta = a%trg_value-b%trg_value
                    if( a%cvtype == 'D' ) delta = ffdev_geometry_get_dihedral_deviation(a%trg_value,b%trg_value)
                    if( abs(delta)*space%scale(i) > 2.0d0*ProjRestoreTol ) then
                        write(reason,'(a,2i6)') 'Conflicting duplicate constraints ',j,i
                        return
                    end if
                end associate
            end do
        end do
    end if

    do iter=0,ProjRestoreMaxIter
        stats%svds = stats%svds+1
        call ffdev_space_factor(space,reason)
        if( reason /= '' ) return
        cut = initial .and. geo%rst%cvtype == 'D' .and. abs(space%c) >= DEV_PI-1.0d-8
        if( space%eta <= goal .and. .not. any(cut) ) return
        if( iter == ProjRestoreMaxIter ) then
            reason = 'Restoration iteration limit'
            return
        end if

        base = geo%crd
        residual = space%c
        merit = 0.5d0*sum((space%scale*residual)**2)
        if( .not. ieee_is_finite(merit) ) then
            reason = 'Nonfinite restoration merit'
            return
        end if
        ! Keep the base Jacobian across rejected evaluations and the alternate branch.
        space%a = space%jac
        ! Start at the negative endpoint and try the other one-sided derivative once.
        where( cut ) residual = -abs(residual)
        accepted = .false.
        do branch=1,merge(2,1,any(cut))
            if( branch == 2 ) then
                where( cut ) residual = -residual
            end if
            call ffdev_space_correction(space,residual,step)
            if( .not. all(ieee_is_finite(step)) ) exit
            cap = ffdev_max_atom_step(step)
            if( cap > ProjRestoreMaxStep ) step = step*(ProjRestoreMaxStep/cap)
            linear = space%scale*matmul(transpose(space%a),step)
            slope = dot_product(space%scale*residual,linear)
            if( .not. ieee_is_finite(slope) .or. slope >= 0 ) cycle
            beta = 1.0d0
            do ls=1,ProjRestoreMaxLS
                geo%crd = base + beta*reshape(step,shape(base))
                if( all(geo%crd == base) ) exit
                call evaluate_cv()
                if( reason == '' ) then
                    next = 0.5d0*sum((space%scale*space%c)**2)
                    if( next < merit .and. next <= merit+ProjRestoreArmijo*beta*slope ) then
                        accepted = .true.
                        exit
                    end if
                end if
                stats%backtracks = stats%backtracks+1
                beta = beta*0.5d0
            end do
            if( accepted ) exit
        end do
        if( .not. accepted ) then
            reason = 'Restoration stagnated or exhausted merit backtracking'
            return
        end if
        stats%corrections = stats%corrections+1
    end do

contains

    ! ==========================================================================
    ! subroutine evaluate_cv
    ! ==========================================================================

    subroutine evaluate_cv()

        stats%cvs = stats%cvs+1
        call ffdev_constraints_eval(geo,space%c,space%jac,reason,initial)
        if( reason /= '' ) return
        space%eta = maxval(abs(space%scale*space%c))
        if( .not. ieee_is_finite(space%eta) ) reason = 'Nonfinite scaled constraint violation'

    end subroutine evaluate_cv

end subroutine ffdev_constraints_restore

end module ffdev_constraint_space
