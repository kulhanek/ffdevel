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

module ffdev_geoopt_al

use ffdev_geoopt_dat
use ffdev_geometry
use ffdev_topology_dat, only: TOPOLOGY
use ffdev_gradient, only: ffdev_gradient_all
use ffdev_gradient_utils, only: ffdev_gradient_allocate,ffdev_gradient_array_rmsg,ffdev_gradient_print_array
use ffdev_restraints, only: ffdev_restraints_cv_value
use ffdev_jacobian, only: ffdev_jacobian_cv_column
use ffdev_utils, only: vcross
use ieee_arithmetic
use ieee_exceptions

implicit none
private
public :: ffdev_constraints_eval,ffdev_geoopt_eval_al,ffdev_geoopt_run_al

!===============================================================================
contains

!===============================================================================
! subroutine ffdev_constraints_eval
!===============================================================================

subroutine ffdev_constraints_eval(geo,c,jac,reason)

    type(GEOMETRY)  :: geo
    real(DEVDP)     :: c(:),jac(:,:)
    character(*)    :: reason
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
                if( abs(c(i)) >= DEV_PI-1.0d-8 ) exit cv_loop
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
! subroutine ffdev_geoopt_eval_al
!===============================================================================

subroutine ffdev_geoopt_eval_al(top,geo,lambda,mu,c,jac,energy,grad,evals,reason,reference)

    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo
    real(DEVDP),intent(in)  :: lambda(:),mu(:)
    real(DEVDP)             :: c(:),jac(:,:),energy,grad(:,:)
    integer                 :: evals
    character(*)            :: reason
    real(DEVDP),optional    :: reference(:)
    ! --------------------------------------------
    integer                 :: i
    ! --------------------------------------------------------------------------

    call ffdev_constraints_eval(geo,c,jac,reason)
    if( reason /= '' ) return
    if( present(reference) ) then
        do i=1,geo%nrst
            if( geo%rst(i)%cvtype /= 'D' ) cycle
            if( abs(c(i)-reference(i)) >= DEV_PI ) then
                write(reason,'(a,i0)') 'Torsion residual crossed branch cut at CV ',i
                return
            end if
        end do
    end if

    call ffdev_gradient_all(top,geo)
    evals = evals + 1
    energy = geo%total_ene + dot_product(c,lambda+0.5d0*mu*c)
    grad = geo%grd + reshape(matmul(jac,lambda+mu*c),shape(grad))
    if( .not. ieee_is_finite(energy) .or. .not. all(ieee_is_finite(grad)) ) reason = 'Nonfinite AL energy or gradient'

end subroutine ffdev_geoopt_eval_al

!===============================================================================
! subroutine ffdev_geoopt_run_al
!===============================================================================

subroutine ffdev_geoopt_run_al(fout,top,geo)

    integer         :: fout
    type(TOPOLOGY)  :: top
    type(GEOMETRY)  :: geo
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
    if( OptimizationMethod /= MINIMIZATION_LBFGS ) then
        geo%constraint_failure = 'Constraints require method l-bfgs'
    else if( DrvSteps /= 0 ) then
        geo%constraint_failure = 'Constraints require fixed targets. Set drvsteps=0'
    else
        call solve_constraints(fout,verbose,top,geo,evals,reason)
        geo%constraint_failure = reason
    end if

    ! A CV can be invalid even when the input MM geometry is well defined.
    ! Refresh physical fields on preflight failure without evaluating the bad CV.
    if( evals == 0 .and. verbose ) write(fout,'(a)') '# AL outer solves = 0 (validation failed)'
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
        if( verbose ) write(fout,'(a,a)') '# AL failed: ',trim(geo%constraint_failure)
    else
        if( verbose ) write(fout,'(a)') '# AL converged'
    end if
    if( verbose ) write(fout,'(a,i0)') '# MM gradient evaluations = ',evals

end subroutine ffdev_geoopt_run_al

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

!===============================================================================
! subroutine solve_constraints
!===============================================================================

subroutine solve_constraints(fout,verbose,top,geo,evals,reason)

    use lbfgsmodule, only: LBFGS,LBFGSCTX
    use ffdev_parallel_dat
    use smf_xyzfile, only: write_xyz

    integer         :: fout,evals
    logical         :: verbose
    type(TOPOLOGY)  :: top
    type(GEOMETRY)  :: geo
    character(*)    :: reason
    ! --------------------------------------------
    type(GEOMETRY)          :: trial
    integer                 :: n,m,i,j,k,outer,maxatom,last_sample
    integer,allocatable     :: group(:)
    real(DEVDP),allocatable :: c(:),jac(:,:),lambda(:),mu(:),grad(:,:),diag(:,:),work(:),reference(:),x(:,:)
    real(DEVDP)             :: penalty(2),previous(2),eta(2),energy,rms,gmax
    logical                 :: valid
    character(96)           :: check
    ! --------------------------------------------------------------------------

    n = 3*geo%natoms
    m = geo%nrst
    allocate(c(m),jac(n,m),group(m),lambda(m),mu(m),reference(m))
    allocate(grad(3,geo%natoms),diag(3,geo%natoms),x(3,geo%natoms))
    allocate(work(n*(2*NumberOfCorrections+1)+2*NumberOfCorrections))

    if( verbose ) then
        write(fout,'(/,a)') '# Augmented Lagrangian constraints (L-BFGS)'
        if( MinEnergyChange >= 0 ) write(fout,'(a)') '# minenergychange ignored for constraints'
    end if
    call ffdev_constraints_eval(geo,c,jac,reason)
    if( reason /= '' ) return
    do i=1,m
        group(i) = merge(1,2,geo%rst(i)%cvtype == 'B')
        do j=1,i-1
            if( geo%rst(i)%cvtype /= geo%rst(j)%cvtype ) cycle
            if( all(geo%rst(i)%ai == geo%rst(j)%ai) .or. all(geo%rst(i)%ai == geo%rst(j)%ai(size(geo%rst(j)%ai):1:-1)) ) then
                if( abs(c(i)-c(j)) > 2*ALTol(group(i)) ) then
                    write(reason,'(a,2i6)') 'Conflicting duplicate constraints ',j,i
                    return
                end if
            end if
        end do
    end do
    penalty = ALMu
    lambda = 0.0d0
    valid = .false.
    last_sample = 0
    reference = c
    call violations()
    if( .not. all(ieee_is_finite(eta)) ) then
        reason = 'Nonfinite scaled constraint violation'
        return
    end if
    previous = eta
    if( verbose ) then
        call report_rank(fout,'Initial',jac)
        ! LAPACK may probe IEEE exception support during workspace setup.
        call ieee_set_flag([ieee_invalid,ieee_divide_by_zero,ieee_overflow],.false.)
        write(fout,'(a)') '# E_MM and E_AL in kcal/mol (old multipliers), distance in A, angles in degrees, KKT in kcal/mol/A'
        write(fout,'(a)') '# OUTER EVALS          E_MM           E_AL       MAXDIST        MAXANG'// &
                          '        RMSKKT        MAXKKT       MU_DIST        MU_ANG'
    end if

    ! The original geometry holds only accepted physical states, never line-search trials.
    call ffdev_geometry_init(trial)
    call ffdev_geometry_copy(trial,geo)
    call ffdev_gradient_allocate(trial)
    do outer=1,ALMaxIter
        mu = penalty(group)
        call inner_solve()
        if( reason /= '' ) exit

        ! At fixed x this update makes the just-minimized AL gradient the KKT residual.
        lambda = lambda + mu*c
        if( .not. all(ieee_is_finite(lambda)) ) then
            reason = 'Nonfinite constraint multipliers'
            exit
        end if
        call violations()
        if( verbose ) then
            if( outer == 1 .or. all(eta <= 1) .or. outer == ALMaxIter .or. evals >= NOptSteps .or. &
                (OutSamples > 0 .and. evals-last_sample >= OutSamples) ) then
                call report_iteration()
                last_sample = evals
            end if
        end if
        if( all(eta <= 1) .and. rms <= MaxRMSG .and. gmax <= MaxG ) exit
        if( evals >= NOptSteps ) then
            reason = 'MM gradient evaluation budget exhausted'
            exit
        end if
        if( outer == ALMaxIter ) then
            reason = 'Maximum AL outer iterations reached'
            exit
        end if
        do k=1,2
            if( eta(k) > 1 .and. eta(k) > ALContract*previous(k) ) then
                if( penalty(k) >= ALMuMax(k)/ALMuFactor ) then
                    penalty(k) = ALMuMax(k)
                else
                    penalty(k) = penalty(k)*ALMuFactor
                end if
            end if
        end do
        previous = eta
    end do
    call ffdev_geometry_destroy(trial)

    if( .not. verbose ) return
    write(fout,'(a,i0)') '# AL outer solves = ',outer
    if( .not. valid ) return
    call ffdev_constraints_eval(geo,c,jac,check)
    if( check /= '' ) then
        reason = check
        return
    end if
    call violations()
    grad = geo%grd + reshape(matmul(jac,lambda),shape(grad))
    rms = ffdev_gradient_array_rmsg(grad,gmax,maxatom)
    write(fout,'(a,3es16.7)') '# Final scaled violation, RMSKKT, MAXKKT = ',maxval(eta),rms,abs(gmax)
    call report_rank(fout,'Final',jac)
    write(fout,'(a)') '# Values in A or degrees. Lambda in kcal/mol/A or kcal/mol/rad.'
    write(fout,'(a)') '# CV TYPE        TARGET         ACTUAL      DEVIATION         LAMBDA'
    do i=1,m
        associate(r => geo%rst(i),scale => merge(1.0d0,DEV_R2D,group(i) == 1))
            write(fout,'(i5,2x,a1,2f17.10,2es17.8)') i,r%cvtype,r%trg_value*scale,r%value*scale,c(i)*scale,lambda(i)
        end associate
    end do
    if( PrintFinalGradient ) then
        write(fout,'(a)') '# Final physical MM gradient'
        call ffdev_gradient_print_array(fout,top,geo%grd)
    end if

contains

    ! ==========================================================================
    ! subroutine violations
    ! ==========================================================================

    subroutine violations()

        integer :: g
        ! ----------------------------------------------------------------------

        eta = 0.0d0
        do g=1,2
            if( any(group == g) ) eta(g) = maxval(abs(c),mask=group == g)/ALTol(g)
        end do

    end subroutine violations

    ! ==========================================================================
    ! subroutine inner_solve
    ! ==========================================================================

    subroutine inner_solve()

        type(LBFGSCTX)  :: ctx
        integer         :: flag,iprint(2),iteration
        logical         :: converged,exceptions(3)
        ! ----------------------------------------------------------------------

        flag = 0
        iprint = [-1,1]
        work = 0.0d0
        diag = 0.0d0
        trial%crd = geo%crd
        do
            call ffdev_geoopt_eval_al(top,trial,lambda,mu,c,jac,energy,grad,evals,reason,reference)
            if( reason /= '' ) return
            rms = ffdev_gradient_array_rmsg(grad,gmax,maxatom)
            call ieee_get_flag([ieee_invalid,ieee_divide_by_zero,ieee_overflow],exceptions)
            if( any(exceptions) ) then
                reason = 'Invalid arithmetic or overflow in AL solve'
                return
            end if
            gmax = abs(gmax)
            converged = rms <= MaxRMSG .and. gmax <= MaxG
            if( flag == 0 .or. converged ) call accept_trial()
            if( verbose .and. .not. (ParallelMode .and. ParallelGeoOptBlock) ) then
                if( OptTrajFile%opened .and. TrajSamples > 0 ) then
                    if( mod(evals,TrajSamples) == 0 ) then
                        OptTrajFile%cvs = trial%crd
                        call write_xyz(DEV_TRAJ,OptTrajFile)
                    end if
                end if
            end if
            if( converged ) return
            if( evals >= NOptSteps ) then
                reason = 'MM gradient evaluation budget exhausted'
                return
            end if

            ! LBFGS overwrites x with its next trial. A new iteration accepts the input.
            iteration = 0
            if( flag /= 0 ) iteration = ctx%iter
            x = trial%crd
            call LBFGS(n,NumberOfCorrections,x,energy,grad,.false.,diag,iprint,1.0d-16,1.0d-16,work,flag,ctx)
            if( flag == 0 ) then
                ! Normal library termination uses a relative norm, so check both absolute limits.
                rms = ffdev_gradient_array_rmsg(grad,gmax,maxatom)
                gmax = abs(gmax)
                if( rms <= MaxRMSG .and. gmax <= MaxG ) then
                    call accept_trial()
                else
                    reason = 'L-BFGS stopped before gradient convergence'
                end if
                return
            else if( flag /= 1 ) then
                write(reason,'(a,i0)') 'L-BFGS driver error ',flag
                return
            end if
            if( iteration > 0 .and. ctx%iter > iteration ) call accept_trial()
            trial%crd = x
        end do

    end subroutine inner_solve

    ! ==========================================================================
    ! subroutine accept_trial
    ! ==========================================================================

    subroutine accept_trial()

        valid = .true.
        reference = c
        call copy_physical(geo,trial)
        geo%rst%value = trial%rst%value

    end subroutine accept_trial

    ! ==========================================================================
    ! subroutine report_iteration
    ! ==========================================================================

    subroutine report_iteration()

        character(14) :: dist,ang,md,ma
        ! ----------------------------------------------------------------------

        dist = '             -'
        ang = dist
        md = dist
        ma = dist
        if( any(group == 1) ) then
            write(dist,'(es14.5)') eta(1)*ALTol(1)
            write(md,'(es14.5)') penalty(1)
        end if
        if( any(group == 2) ) then
            write(ang,'(es14.5)') eta(2)*ALTol(2)*DEV_R2D
            write(ma,'(es14.5)') penalty(2)
        end if
        write(fout,'(i6,i7,2f15.7,2a14,2es14.5,2a14)') outer,evals,geo%total_ene,energy,dist,ang,rms,gmax,md,ma

    end subroutine report_iteration

end subroutine solve_constraints

!===============================================================================
! subroutine report_rank
!===============================================================================

subroutine report_rank(fout,label,jac)

    integer         :: fout
    character(*)    :: label
    real(DEVDP)     :: jac(:,:)
    ! --------------------------------------------
    real(DEVDP),allocatable :: a(:,:),sig(:),work(:)
    real(DEVDP)             :: unused(1)
    integer,allocatable     :: iwork(:)
    integer                 :: i,m,n,k,info,rank
    ! --------------------------------------------------------------------------

    m = size(jac,1)
    n = size(jac,2)
    k = min(m,n)
    allocate(a(m,n),sig(k),iwork(8*k),work(1))
    do i=1,n
        a(:,i) = jac(:,i)/norm2(jac(:,i))
    end do
    ! Only singular values are needed for the normalized column diagnostic.
    call dgesdd('N',m,n,a,m,sig,unused,1,unused,1,work,-1,iwork,info)
    if( info == 0 ) then
        i = ceiling(work(1))
        deallocate(work)
        allocate(work(i))
        call dgesdd('N',m,n,a,m,sig,unused,1,unused,1,work,i,iwork,info)
    end if
    if( info /= 0 ) then
        write(fout,'(a)') '# Constraint SVD unavailable'
        return
    end if
    rank = count(sig > max(ALRcond,epsilon(1.0d0)*max(m,n))*sig(1))
    write(fout,'(3a,i0,a,i0)') '# ',label,' normalized constraint rank = ',rank,' / ',n
    write(fout,'(a,*(1x,es12.5))') '# Singular values:',sig
    if( rank < n ) write(fout,'(a)') '# Redundant constraints. Multipliers may be nonunique.'

end subroutine report_rank

end module ffdev_geoopt_al
