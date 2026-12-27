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

module ffdev_constraints

use ffdev_geoopt_dat
use ffdev_geometry
use ffdev_topology_dat, only: TOPOLOGY
use ffdev_gradient, only: ffdev_gradient_all
use ffdev_gradient_utils, only: ffdev_gradient_allocate
use ffdev_restraints, only: ffdev_restraints_cv_value
use ffdev_jacobian, only: ffdev_jacobian_cv_column
use ffdev_utils, only: vcross
use ieee_arithmetic
use ieee_exceptions

implicit none
private
public :: ffdev_constraints_eval,ffdev_constraints_run,copy_physical

!===============================================================================
contains

!===============================================================================
! subroutine ffdev_constraints_eval
!===============================================================================

subroutine ffdev_constraints_eval(geo,c,jac,reason,restoring)

    type(GEOMETRY)  :: geo
    real(DEVDP)     :: c(:),jac(:,:)
    character(*)    :: reason
    logical,optional :: restoring
    ! --------------------------------------------
    character(12)   :: index_text
    integer         :: i,j,k,n
    real(DEVDP)     :: u(3),v(3),target,threshold
    ! --------------------------------------------------------------------------

    reason = 'Nonfinite Cartesian coordinates'
    if( .not. all(ieee_is_finite(geo%crd)) ) return
    reason = 'Missing constraint data'
    if( .not. associated(geo%rst) ) return
    if( size(geo%rst) /= geo%nrst ) return
    cv_loop: do i=1,geo%nrst
        associate(r => geo%rst(i))
            target = r%trg_value
            reason = 'Invalid target for CV'
            if( .not. ieee_is_finite(target) ) exit cv_loop
            select case(r%cvtype)
                case('B')
                    n = 2
                    if( target <= 0 ) exit cv_loop
                case('A')
                    n = 3
                    if( target <= 0 .or. target >= DEV_PI ) exit cv_loop
                case('D')
                    n = 4
                    ! Allow equivalent periodic targets, within the wrapper's integer range.
                    if( abs(target) > real(huge(1),DEVDP) ) exit cv_loop
                case default
                    reason = 'Unsupported constraint type at CV'
                    exit cv_loop
            end select
            reason = 'Invalid or repeated atom index at CV'
            if( .not. associated(r%ai) ) exit cv_loop
            if( size(r%ai) /= n ) exit cv_loop
            if( any(r%ai < 1) .or. any(r%ai > geo%natoms) ) exit cv_loop
            do j=2,n
                if( any(r%ai(:j-1) == r%ai(j)) ) exit cv_loop
            end do
            reason = 'Coincident atoms at CV'
            do j=2,n
                do k=1,j-1
                    if( norm2(geo%crd(:,r%ai(j))-geo%crd(:,r%ai(k))) < 1.0d-10 ) exit cv_loop
                end do
            end do
            reason = 'Nearly linear angle or undefined torsion plane at CV'
            ! Bonded angle gradients use a clipped reciprocal below sin(theta)=0.001.
            threshold = merge(1.0d-3,1.0d-7,n == 3)
            do j=2,n-1
                u = geo%crd(:,r%ai(j-1)) - geo%crd(:,r%ai(j))
                v = geo%crd(:,r%ai(j+1)) - geo%crd(:,r%ai(j))
                if( norm2(vcross(u/norm2(u),v/norm2(v))) <= threshold ) exit cv_loop
            end do
            r%value = ffdev_restraints_cv_value(geo%crd,r)
            c(i) = r%value - target
            if( r%cvtype == 'D' ) then
                c(i) = ffdev_geometry_get_dihedral_deviation(r%value,target)
                reason = 'Antipodal torsion residual at CV'
                ! Only restoration can try a one-sided correction at the cut.
                if( abs(c(i)) >= DEV_PI-1.0d-8 ) then
                    if( .not. present(restoring) ) exit cv_loop
                    if( .not. restoring ) exit cv_loop
                end if
            end if
            call ffdev_jacobian_cv_column(geo%crd,r,jac(:,i))
            reason = 'Invalid value or derivative at CV'
            if( .not. ieee_is_finite(c(i)) .or. .not. all(ieee_is_finite(jac(:,i))) ) exit cv_loop
            if( norm2(jac(:,i)) == 0 ) exit cv_loop
        end associate
    end do cv_loop
    if( i <= geo%nrst ) then
        write(index_text,'(i0)') i
        reason = trim(reason)//' '//trim(index_text)
    else
        reason = ''
    end if

end subroutine ffdev_constraints_eval

!===============================================================================
! subroutine ffdev_constraints_run
!===============================================================================

subroutine ffdev_constraints_run(fout,top,geo,label,solve_constraints)

    integer         :: fout
    type(TOPOLOGY)  :: top
    type(GEOMETRY)  :: geo
    character(*)    :: label
    interface
        subroutine solve_constraints(fout,verbose,top,geo,evals,reason)
            import TOPOLOGY,GEOMETRY
            integer,intent(in)           :: fout
            logical,intent(in)           :: verbose
            type(TOPOLOGY),intent(inout) :: top
            type(GEOMETRY),intent(inout) :: geo
            integer,intent(inout)        :: evals
            character(*),intent(out)     :: reason
        end subroutine solve_constraints
    end interface
    ! --------------------------------------------
    type(ieee_status_type) :: environment
    type(GEOMETRY)  :: physical
    integer         :: evals
    character(96)   :: reason
    logical         :: verbose
    ! --------------------------------------------------------------------------

    verbose = fout > 0 .and. fout /= DEV_NULL
    geo%rst_energy = 0.0d0
    if( associated(geo%rst_grd) ) geo%rst_grd = 0.0d0
    evals = 0
    ! A bad trial must not trap the entire batch in a floating-point debug build.
    call ieee_get_status(environment)
    call ieee_set_halting_mode(ieee_invalid,.false.)
    call ieee_set_halting_mode(ieee_divide_by_zero,.false.)
    call ieee_set_halting_mode(ieee_overflow,.false.)
    call ieee_set_flag([ieee_invalid,ieee_divide_by_zero,ieee_overflow],.false.)
    if( label == 'AL' .and. OptimizationMethod /= MINIMIZATION_LBFGS ) then
        geo%constraint_failure = 'Constraints require method l-bfgs'
    else if( DrvSteps /= 0 ) then
        geo%constraint_failure = 'Constraints require fixed targets. Set drvsteps=0'
    else
        call solve_constraints(fout,verbose,top,geo,evals,reason)
        geo%constraint_failure = reason
    end if

    ! A CV can be invalid even when the input MM geometry is well defined.
    ! Refresh physical fields on preflight failure without evaluating the bad CV.
    if( label == 'AL' .and. evals == 0 .and. verbose ) write(fout,'(a)') '# AL outer solves = 0 (validation failed)'
    if( evals == 0 .and. all(ieee_is_finite(geo%crd)) ) then
        call ffdev_geometry_init(physical)
        physical%natoms = geo%natoms
        allocate(physical%crd(3,geo%natoms))
        physical%crd = geo%crd
        call ffdev_gradient_allocate(physical)
        call ffdev_gradient_all(top,physical)
        evals = 1
        if( ieee_is_finite(physical%total_ene) .and. all(ieee_is_finite(physical%grd)) ) then
            call copy_physical(geo,physical)
        else if( label == 'Projected' ) then
            call copy_physical(geo,physical)
            geo%constraint_failure = trim(geo%constraint_failure)//'. Nonfinite input MM evaluation'
        end if
        call ffdev_geometry_destroy(physical)
    end if
    call ieee_set_status(environment)
    !$omp atomic
    NumberOfGrdEvals = NumberOfGrdEvals + evals
    !$omp end atomic
    geo%trg_crd_optfailed = geo%constraint_failure /= ''
    geo%exact_constraints = .not. geo%trg_crd_optfailed
    if( geo%trg_crd_optfailed ) then
        !$omp atomic
        NumberOfFailedRuns = NumberOfFailedRuns + 1
        !$omp end atomic
        if( verbose ) write(fout,'(a,a)') '# '//label//' failed: ',trim(geo%constraint_failure)
    else
        if( verbose ) write(fout,'(a)') '# '//label//' converged'
    end if
    if( verbose ) write(fout,'(a,i0)') '# MM gradient evaluations = ',evals

end subroutine ffdev_constraints_run

!===============================================================================
! subroutine copy_physical
!===============================================================================

subroutine copy_physical(geo,trial)

    type(GEOMETRY)             :: geo
    type(GEOMETRY),intent(in)  :: trial
    ! --------------------------------------------------------------------------

    geo%crd = trial%crd
    geo%grd = trial%grd
    geo%total_ene = trial%total_ene
    geo%bond_ene = trial%bond_ene
    geo%angle_ene = trial%angle_ene
    geo%dih_ene = trial%dih_ene
    geo%impropr_ene = trial%impropr_ene
    geo%ele14_ene = trial%ele14_ene
    geo%rep14_ene = trial%rep14_ene
    geo%dis14_ene = trial%dis14_ene
    geo%ele_ene = trial%ele_ene
    geo%rep_ene = trial%rep_ene
    geo%dis_ene = trial%dis_ene
    geo%solel_ene = trial%solel_ene
    geo%solnp_ene = trial%solnp_ene

end subroutine copy_physical

end module ffdev_constraints
