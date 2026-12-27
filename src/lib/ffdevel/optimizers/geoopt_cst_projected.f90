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

module ffdev_geoopt_cst_projected

use ffdev_geoopt_dat
use ffdev_constraints
use ffdev_constraint_space
use ffdev_geometry
use ffdev_topology_dat, only: TOPOLOGY
use ffdev_gradient, only: ffdev_gradient_all
use ffdev_gradient_utils, only: ffdev_gradient_allocate,ffdev_gradient_print_array
use ieee_arithmetic

implicit none
private
public :: ffdev_geoopt_cst_projected_run,TANGENT_HISTORY
public :: ffdev_geoopt_cst_projected_history_update,ffdev_geoopt_cst_projected_history_direction

type TANGENT_HISTORY
    real(DEVDP),allocatable :: s(:,:)  ! Tangent displacements (angstrom)
    real(DEVDP),allocatable :: y(:,:)  ! Tangent gradient differences (kcal/mol/angstrom)
    real(DEVDP),allocatable :: rho(:)  ! Reciprocal curvature 1/(s dot y) (mol/kcal)
    real(DEVDP),allocatable :: coef(:) ! Scratch coefficients for the two-loop recursion
    integer                 :: count = 0,skips = 0
end type TANGENT_HISTORY

contains

! ==============================================================================
! subroutine ffdev_geoopt_cst_projected_history_direction
!
! Apply the L-BFGS two-loop recursion in the current tangent space.
!
! hist - stored curvature pairs and scratch coefficients
! gt   - projected Cartesian gradient (kcal/mol/angstrom)
! p    - resulting descent displacement (angstrom)
! ==============================================================================

subroutine ffdev_geoopt_cst_projected_history_direction(hist,gt,p)

    type(TANGENT_HISTORY),intent(inout) :: hist
    real(DEVDP),intent(in)              :: gt(:)
    real(DEVDP),intent(out)             :: p(:)
    ! --------------------------------------------
    integer                             :: i
    real(DEVDP)                         :: beta,gamma
    ! --------------------------------------------------------------------------

    associate(s => hist%s,y => hist%y,rho => hist%rho,a => hist%coef,k => hist%count)

        ! Remove gradient-difference contributions from newest to oldest.
        p = gt
        do i=k,1,-1
            a(i) = rho(i)*dot_product(s(:,i),p)
            p = p-a(i)*y(:,i)
        end do

        ! Bound the initial inverse Hessian scale using the newest pair.
        gamma = ProjSDScale
        if( k .gt. 0 ) then
            gamma = dot_product(s(:,k),y(:,k))/dot_product(y(:,k),y(:,k))
            gamma = min(10.0d0,max(1.0d-6,gamma))
        end if
        p = gamma*p

        ! Apply displacement corrections in chronological order.
        do i=1,k
            beta = rho(i)*dot_product(y(:,i),p)
            p = p+(a(i)-beta)*s(:,i)
        end do
        p = -p
    end associate

end subroutine ffdev_geoopt_cst_projected_history_direction

! ==============================================================================
! subroutine ffdev_geoopt_cst_projected_history_update
!
! Transport earlier pairs to the new tangent space and retain usable curvature.
!
! hist    - limited-memory history, ordered from oldest to newest
! space   - constraint space at the accepted geometry
! step    - proposed tangent displacement before restoration (angstrom)
! oldgt   - previous projected gradient (kcal/mol/angstrom)
! gt      - current projected gradient (kcal/mol/angstrom)
! floor_x - displacement threshold for coordinate roundoff (angstrom)
! ==============================================================================

subroutine ffdev_geoopt_cst_projected_history_update(hist,space,step,oldgt,gt,floor_x)

    type(TANGENT_HISTORY),intent(inout) :: hist
    type(CV_SPACE),intent(in)           :: space
    real(DEVDP),intent(in)              :: step(:),oldgt(:),gt(:),floor_x
    ! --------------------------------------------
    integer                             :: i,k,limit
    real(DEVDP)                         :: s(size(gt)),y(size(gt)),sn,yn,sy,smin,ymin,floor_g
    ! --------------------------------------------------------------------------

    ! Allocate the history once per optimization.
    if( .not. allocated(hist%s) ) then
        allocate(hist%s(size(gt),NumberOfCorrections),hist%y(size(gt),NumberOfCorrections))
        allocate(hist%rho(NumberOfCorrections),hist%coef(NumberOfCorrections))
    end if
    limit = size(hist%rho)
    floor_g = 64*epsilon(1.0d0)*max(1.0d0,norm2(oldgt),norm2(gt))
    k = 0

    ! Compact transported pairs in place, then append the new tangent secant.
    do i=1,hist%count+1
        if( i .le. hist%count ) then
            s = hist%s(:,i)
            y = hist%y(:,i)
            ymin = max(floor_g,1.0d-8*norm2(y))
            call ffdev_space_project(space,y)
        else
            s = step
            ymin = floor_g
            y = oldgt
            call ffdev_space_project(space,y)
            y = gt-y
        end if

        ! Reject pairs lost in projection or lacking positive curvature.
        smin = max(floor_x,1.0d-8*norm2(s))
        call ffdev_space_project(space,s)
        sn = norm2(s)
        yn = norm2(y)
        sy = dot_product(s,y)
        if( .not. all(ieee_is_finite([sn,yn,sy])) .or. sn .le. smin .or. yn .le. ymin .or. &
            sy .le. max(tiny(sy),ProjCurvatureTol*sn*yn) ) then
            hist%skips = hist%skips+1
            cycle
        end if

        ! Discard the oldest pair only when the new pair qualifies.
        if( k .eq. limit ) then
            hist%s(:,:k-1) = hist%s(:,2:k)
            hist%y(:,:k-1) = hist%y(:,2:k)
            hist%rho(:k-1) = hist%rho(2:k)
            k = k-1
        end if
        k = k+1
        hist%s(:,k) = s
        hist%y(:,k) = y
        hist%rho(k) = 1.0d0/sy
    end do
    hist%count = k

end subroutine ffdev_geoopt_cst_projected_history_update

! ==============================================================================
! subroutine ffdev_geoopt_cst_projected_run
!
! Run constrained minimization with projected steepest descent or L-BFGS.
!
! fout - output unit for optimization diagnostics
! top  - topology used and updated by MM evaluations
! geo  - input geometry and resulting constrained optimization state
! ==============================================================================

subroutine ffdev_geoopt_cst_projected_run(fout,top,geo)

    integer,intent(in)           :: fout
    type(TOPOLOGY),intent(inout) :: top
    type(GEOMETRY),intent(inout) :: geo
    ! --------------------------------------------------------------------------

    call ffdev_constraints_run(fout,top,geo,'Projected',solve_projected)

end subroutine ffdev_geoopt_cst_projected_run

! ==============================================================================
! subroutine solve_projected
!
! Restore feasibility and minimize the physical energy along the constraint surface.
!
! fout    - output unit for optimization diagnostics
! verbose - enable progress reports and trajectory sampling
! top     - topology used and updated by MM evaluations
! geo     - starting geometry and last accepted state
! evals   - cumulative number of MM gradient evaluations
! reason  - failure description or an empty string on convergence
! ==============================================================================

subroutine solve_projected(fout,verbose,top,geo,evals,reason)

    use ffdev_parallel_dat
    use smf_xyzfile, only: write_xyz

    integer,intent(in)           :: fout
    logical,intent(in)           :: verbose
    type(TOPOLOGY),intent(inout) :: top
    type(GEOMETRY),intent(inout) :: geo
    integer,intent(inout)        :: evals
    character(*),intent(out)     :: reason
    ! --------------------------------------------
    type(GEOMETRY)          :: trial
    type(CV_SPACE)          :: space(2)
    type(TANGENT_HISTORY)   :: hist
    type(RESTORE_STATS)     :: stats
    real(DEVDP),allocatable :: gradient(:),gt(:),p(:),step(:),proposal(:,:),scale(:),lambda(:),kkt(:)
    real(DEVDP)             :: alpha,rms,peak,slope,sd_scale,goal,floor_x
    integer                 :: n,m,i,base,candidate,steps,attempts,rejected,rest,initial_rest,resets,rank_changes
    logical                 :: accepted,done,lbfgs
    character(96)           :: last
    ! --------------------------------------------------------------------------

    ! Reserve separate work arrays for Cartesian and constraint coordinates.
    n = 3*geo%natoms
    m = geo%nrst
    allocate(gradient(n),gt(n),p(n),step(n),proposal(3,geo%natoms),scale(m),lambda(m),kkt(n))
    lbfgs = OptimizationMethod .eq. MINIMIZATION_LBFGS
    if( verbose ) then
        if( lbfgs ) then
            write(fout,'(/,a)') '# Projected L-BFGS'
        else
            write(fout,'(/,a)') '# Projected steepest descent'
        end if
        if( MinEnergyChange .ge. 0 ) write(fout,'(a)') '# minenergychange ignored for constraints'
    end if

    ! Scale each constraint by its distance or angular tolerance.
    if( .not. associated(geo%rst) ) then
        reason = 'Missing constraint data'
        return
    end if
    if( size(geo%rst) .lt. m ) then
        reason = 'Incomplete constraint data'
        return
    end if
    do i=1,m
        scale(i) = 1.0d0/merge(ProjTol(1),ProjTol(2),geo%rst(i)%cvtype .eq. 'B')
    end do
    base = 1
    call ffdev_space_init(space(1),n,scale)
    call ffdev_space_init(space(2),n,scale)

    ! Validate before copying atom lists and retain original values on initial failure.
    stats%cvs = 1
    call ffdev_constraints_eval(geo,space(1)%c,space(1)%jac,reason,.true.)
    if( reason .ne. '' ) return
    call ffdev_geometry_init(trial)
    call ffdev_geometry_copy(trial,geo)
    call ffdev_gradient_allocate(trial)
    steps = 0
    attempts = 0
    rejected = 0
    rank_changes = 0
    resets = 0
    alpha = 0.0d0
    sd_scale = ProjSDScale

    ! Keep residual noise below small energy decreases near stationarity.
    floor_x = 64*epsilon(1.0d0)*max(1.0d0,maxval(abs(geo%crd)))
    goal = min(ProjRestoreTol,max(1.0d-5,floor_x*maxval(scale)))
    call ffdev_constraints_restore(trial,space(base),stats,reason,.true.,goal)
    rest = stats%corrections
    initial_rest = rest
    if( reason .eq. '' ) then
        call evaluate_mm(reason)
        if( reason .ne. '' ) then
            if( evals .lt. NOptSteps ) then
                trial%crd = geo%crd
                call evaluate_mm(last)
                call copy_physical(geo,trial)
            else
                call copy_physical(geo,trial)
                geo%rst%value = trial%rst%value
            end if
        end if
    end if
    if( reason .eq. '' ) then

        ! Start the iteration from the first feasible point with a finite gradient.
        call commit_trial()
        if( verbose ) then
            write(fout,'(a)') '# E_MM kcal/mol, gradients kcal/mol/A, distances A, angles degrees'
            write(fout,'(a)') '# STEP EVALS            E_MM      RMSPROJ      MAXPROJ      MAXDIST       MAXANG'// &
                              ' RANK REST   LS       ALPHA  MEM          ETA'
        end if
        do
            if( .not. all(ieee_is_finite(gt)) ) then
                reason = 'Nonfinite projected gradient'
                exit
            end if
            done = space(base)%eta .le. 1 .and. rms .le. MaxRMSG .and. peak .le. MaxG
            if( verbose ) call sample()
            if( done ) exit
            if( evals .ge. NOptSteps .or. steps .ge. NOptSteps ) then
                reason = 'MM gradient evaluation budget exhausted'
                exit
            end if

            ! Keep the accepted constraint space intact during backtracking.
            candidate = 3-base
            attempts = 0
            if( hist%count .gt. 0 ) then
                call ffdev_geoopt_cst_projected_history_direction(hist,gt,p)
            else
                p = -sd_scale*gt
            end if
            call search()

            ! Retry with steepest descent if the quasi-Newton search failed.
            if( .not. accepted .and. hist%count .gt. 0 .and. evals .lt. NOptSteps ) then
                hist%count = 0
                resets = resets+1
                p = -ProjSDScale*gt
                call search()
            end if
            if( .not. accepted ) then
                reason = last
                exit
            end if

            ! Save the old projected gradient in p before committing the new point.
            if( .not. lbfgs ) sd_scale = min(ProjSDScale,1.2d0*alpha*sd_scale)
            p = gt
            steps = steps+1
            base = candidate
            call commit_trial()
            if( lbfgs ) call ffdev_geoopt_cst_projected_history_update(hist,space(base),step,p,gt,floor_x)
        end do
        if( verbose ) call report_final()
    end if
    if( verbose ) then

        ! Summarize restoration and search costs, including failed attempts.
        write(fout,'(a,3(1x,i0))') '# Accepted steps, rejected trials, initial corrections =',steps,rejected,initial_rest
        write(fout,'(a,4(1x,i0))') '# CV/Jacobian evaluations, SVDs, corrections, merit backtracks =', &
                                  stats%cvs,stats%svds,stats%corrections,stats%backtracks
        write(fout,'(a,i0)') '# Trials rejected for rank change = ',rank_changes
        write(fout,'(a,2(1x,i0))') '# Curvature skips, history resets =',hist%skips,resets
    end if
    call ffdev_geometry_destroy(trial)

contains

    ! ==========================================================================
    ! subroutine evaluate_mm
    !
    ! Evaluate the trial energy and gradient and charge the evaluation budget.
    !
    ! status - empty on success or a diagnostic for nonfinite results
    ! ==========================================================================

    subroutine evaluate_mm(status)

        character(*),intent(out) :: status
        ! ----------------------------------------------------------------------

        call ffdev_gradient_all(top,trial)
        evals = evals+1
        status = ''
        if( .not. ieee_is_finite(trial%total_ene) .or. .not. all(ieee_is_finite(trial%grd)) ) then
            status = 'Nonfinite physical MM evaluation'
        end if

    end subroutine evaluate_mm

    ! ==========================================================================
    ! subroutine commit_trial
    !
    ! Copy the accepted physical state to geo and recompute the projected
    ! gradient and its RMS and maximum absolute components (kcal/mol/angstrom).
    ! ==========================================================================

    subroutine commit_trial()

        call copy_physical(geo,trial)
        geo%rst%value = trial%rst%value
        gradient = reshape(geo%grd,[n])
        gt = gradient
        call ffdev_space_project(space(base),gt)
        rms = norm2(gt)/sqrt(real(n,DEVDP))
        peak = maxval(abs(gt))

    end subroutine commit_trial

    ! ==========================================================================
    ! subroutine search
    !
    ! Backtrack along p until restoration and the Armijo test both succeed.
    ! Leave the accepted point in trial or record the failure in last.
    ! ==========================================================================

    subroutine search()

        integer         :: ls,before
        real(DEVDP)     :: length,correction
        ! ----------------------------------------------------------------------

        ! Require a finite tangent direction with sufficient downhill slope.
        accepted = .false.
        last = 'Invalid or insufficient projected descent'
        call ffdev_space_project(space(base),p)
        if( .not. all(ieee_is_finite(p)) .or. norm2(p) .eq. 0 ) return
        slope = dot_product(gradient,p)
        if( .not. ieee_is_finite(slope) ) return
        if( slope .ge. -1.0d-8*norm2(gt)*norm2(p) ) return

        ! Limit the largest atomic displacement before starting backtracking.
        alpha = min(1.0d0,ProjMaxStep/ffdev_max_atom_step(p))
        do ls=1,ProjLSMaxIter
            if( evals .ge. NOptSteps ) then
                last = 'MM gradient evaluation budget exhausted'
                return
            end if
            step = alpha*p
            length = norm2(step)
            if( length .le. floor_x ) then
                last = 'Projected step below coordinate precision'
                return
            end if

            ! Restore the proposal before checking the actual displacement.
            attempts = attempts+1
            proposal = geo%crd + reshape(step,shape(proposal))
            trial%crd = proposal
            before = stats%corrections
            call ffdev_constraints_restore(trial,space(candidate),stats,last,.false.,goal)
            rest = stats%corrections-before
            if( last .eq. '' ) then
                correction = norm2(trial%crd-proposal)
                if( space(candidate)%rank .ne. space(base)%rank ) then
                    rank_changes = rank_changes+1
                    last = 'Constraint rank changed'
                else if( correction .gt. ProjCorrRatio*length+floor_x ) then
                    last = 'Nonlocal restoration correction'
                else if( ffdev_max_atom_step(reshape(trial%crd-geo%crd,[n])) .gt. ProjMaxStep ) then
                    last = 'Restored step exceeds cap'
                else if( norm2(trial%crd-geo%crd) .le. floor_x ) then
                    last = 'Restored step below coordinate precision'
                else

                    ! Test physical energy decrease only for local, rank-preserving steps.
                    call evaluate_mm(last)
                    if( last .eq. '' ) then
                        if( trial%total_ene .lt. geo%total_ene .and. &
                            trial%total_ene .le. geo%total_ene+ProjArmijo*alpha*slope ) then
                            accepted = .true.
                            return
                        end if
                        last = 'Physical Armijo test failed'
                    end if
                end if
            end if
            rejected = rejected+1
            alpha = alpha*ProjLSShrink
        end do
        last = 'Line search exhausted: '//trim(last)

    end subroutine search

    ! ==========================================================================
    ! subroutine sample
    !
    ! Report constraint deviations and projected gradients at the requested
    ! intervals and write trajectory frames independently of the log interval.
    ! ==========================================================================

    subroutine sample()

        real(DEVDP) :: dist,ang
        ! ----------------------------------------------------------------------

        if( steps .eq. 0 .or. done .or. evals .ge. NOptSteps .or. &
            (OutSamples .gt. 0 .and. mod(steps,max(1,OutSamples)) .eq. 0) ) then
            associate(s => space(base))
                dist = max(0.0d0,maxval(abs(s%c),mask=geo%rst%cvtype .eq. 'B'))
                ang = max(0.0d0,maxval(abs(s%c),mask=geo%rst%cvtype .ne. 'B'))*DEV_R2D
                write(fout,'(i6,i6,es19.10,4es13.5,3i5,es12.4,i5,es13.5)') steps,evals,geo%total_ene,rms,peak,dist,ang, &
                    s%rank,rest,attempts,alpha,hist%count,s%eta
            end associate
        end if

        ! Avoid concurrent writes to the shared trajectory.
        if( ParallelMode .and. ParallelGeoOptBlock ) return
        if( .not. OptTrajFile%opened .or. TrajSamples .le. 0 ) return
        if( mod(steps,TrajSamples) .eq. 0 ) then
            OptTrajFile%cvs = geo%crd
            call write_xyz(DEV_TRAJ,OptTrajFile)
        end if

    end subroutine sample

    ! ==========================================================================
    ! subroutine report_final
    !
    ! Report final constraint rank, stationarity and Lagrange multipliers.
    ! Convert angular values to degrees while retaining derivatives per radian.
    ! ==========================================================================

    subroutine report_final()

        integer     :: j
        real(DEVDP) :: factor
        ! ----------------------------------------------------------------------

        associate(s => space(base),r => space(base)%rank)

            ! Compare the Lagrangian gradient with the tangent projection.
            call ffdev_space_multipliers(s,gradient,lambda)
            kkt = gradient+matmul(s%jac,lambda)
            write(fout,'(a,es24.15)') '# Final physical energy = ',geo%total_ene
            write(fout,'(a,i0,a,i0)') '# Final tolerance-scaled rank = ',r,' / ',m
            write(fout,'(a,3es16.7)') '# Retained sigma max, min, condition = ',s%sig(1),s%sig(r),s%sig(1)/s%sig(r)
            write(fout,'(a,3es16.7)') '# Final scaled violation, RMSPROJ, MAXPROJ = ',s%eta,rms,peak
            write(fout,'(a,es16.7)') '# Max |g + J lambda - gT| = ',maxval(abs(kkt-gt))
            if( r .lt. m ) write(fout,'(a)') '# Nonunique multipliers. Minimum norm in scaled multiplier coordinates.'
            write(fout,'(a)') '# Values in A or degrees. L = E + lambda*c. Lambda in kcal/mol/A or kcal/mol/rad.'
            write(fout,'(a)') '# CV TYPE        TARGET         ACTUAL      DEVIATION         LAMBDA'
            do j=1,m
                factor = merge(1.0d0,DEV_R2D,geo%rst(j)%cvtype .eq. 'B')
                write(fout,'(i5,2x,a1,2f17.10,2es17.8)') j,geo%rst(j)%cvtype,geo%rst(j)%trg_value*factor, &
                    geo%rst(j)%value*factor,s%c(j)*factor,lambda(j)
            end do
        end associate
        if( PrintFinalGradient ) call ffdev_gradient_print_array(fout,top,geo%grd)

    end subroutine report_final

end subroutine solve_projected

end module ffdev_geoopt_cst_projected
