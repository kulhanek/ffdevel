! Built and run by constraints.py
program test_projected

    use ffdev_geoopt
    use ffdev_geoopt_dat
    use ffdev_constraint_space
    use ffdev_geoopt_cst_projected

    implicit none
    type(CV_SPACE)        :: space
    type(TANGENT_HISTORY) :: hist
    character(96)         :: reason
    real(DEVDP)           :: a(3),b(3),pa(3),pb(3),lambda(3),dx(3),p(3),eye(3,3),h(3,3),v(3,3)
    integer               :: i,j
    ! --------------------------------------------------------------------------

    call ffdev_geoopt_set_default()
    call ffdev_space_init(space,3,[1.0d0,2.0d0,4.0d0])
    space%jac = 0
    call ffdev_space_factor(space,reason)
    if( reason == '' .or. space%rank /= 0 ) error stop 'zero rank'
    eye = 0
    do i=1,3
        eye(i,i) = 1
    end do
    a = [1.0d0,2.0d0,-3.0d0]
    b = [-2.0d0,1.0d0,4.0d0]
    do j=1,2
        space%jac = eye
        if( j == 2 ) space%jac(:,3) = eye(:,1)
        call ffdev_space_factor(space,reason)
        if( reason /= '' .or. space%rank /= 4-j ) error stop 'rank'
        pa = a
        pb = b
        call ffdev_space_project(space,pa)
        call ffdev_space_project(space,pb)
        if( abs(dot_product(pa,b)-dot_product(a,pb)) > 1d-12 ) error stop 'symmetry'
        dx = pa
        call ffdev_space_project(space,dx)
        if( norm2(dx-pa) > 1d-12 ) error stop 'idempotence'
        if( norm2(matmul(transpose(space%u(:,:space%rank)),pa)) > 1d-12 ) error stop 'normal component'
        call ffdev_space_multipliers(space,a,lambda)
        if( norm2(a+matmul(space%jac,lambda)-pa) > 1d-12 ) error stop 'native multiplier'
    end do
    if( abs(lambda(3)-16*lambda(1)) > 1d-12 ) error stop 'scaled minimum norm'
    call ffdev_space_correction(space,[1d0,2d0,1d0],dx)
    if( norm2(dx+[1d0,2d0,0d0]) > 1d-12 ) error stop 'minimum displacement'
    call ffdev_space_correction(space,[1d0,2d0,-1d0],dx)
    if( abs(dx(1)-15d0/17) > 1d-12 ) error stop 'weighted conflicting constraints'
    space%jac(:,3) = 1d-12*eye(:,3)
    call ffdev_space_factor(space,reason)
    call ffdev_space_correction(space,[1d0,2d0,1d0],dx)
    if( space%rank /= 2 .or. abs(dx(3)) > 1d-12 ) error stop 'truncated residual'

    ! Identity transport, with dense inverse BFGS as an independent reference.
    space%rank = 0
    call ffdev_geoopt_cst_projected_history_update(hist,space,a,0*a,2*a+b,1d-14)
    call ffdev_geoopt_cst_projected_history_update(hist,space,b,0*b,2*b,1d-14)
    if( hist%count /= 2 ) error stop 'positive curvature'
    h = 0.5d0*eye
    do i=1,2
        do j=1,3
            v(:,j) = eye(:,j)-hist%rho(i)*hist%s(:,i)*hist%y(j,i)
        end do
        h = matmul(v,matmul(h,transpose(v)))
        do j=1,3
            h(:,j) = h(:,j)+hist%rho(i)*hist%s(:,i)*hist%s(j,i)
        end do
    end do
    call ffdev_geoopt_cst_projected_history_direction(hist,a,p)
    if( norm2(p+matmul(h,a)) > 1d-12 ) error stop 'two loop'
    call ffdev_geoopt_cst_projected_history_update(hist,space,a,a,0*a,1d-14)
    if( hist%count /= 2 .or. hist%skips /= 1 ) error stop 'bad curvature'
    space%rank = 1
    space%u(:,1) = eye(:,3)
    call ffdev_geoopt_cst_projected_history_update(hist,space,eye(:,3),a,pa,1d-14)
    if( hist%count /= 2 .or. any(hist%s(3,:2) /= 0) .or. any(hist%y(3,:2) /= 0) ) error stop 'transport'
    call circle(.false.)
    call circle(.true.)
    print *, 'Projection, history and circle checks passed'

contains

! ==============================================================================
! subroutine circle
! ==============================================================================

subroutine circle(lbfgs)

    logical                 :: lbfgs
    ! --------------------------------------------
    type(TANGENT_HISTORY)   :: memory
    real(DEVDP)             :: x(2),old(2),gt(2),step(2),trial(2),eps,error
    integer                 :: k
    ! --------------------------------------------------------------------------

    call ffdev_space_init(space,2,[1d6])
    x = [0.6d0,1.4d0]
    call retract(x)
    gt = [-1d0,0d0]
    call ffdev_space_project(space,gt)
    do k=1,120
        if( norm2(gt) < 1d-9 ) exit
        step = -0.5d0*gt
        if( lbfgs .and. memory%count > 0 ) call ffdev_geoopt_cst_projected_history_direction(memory,gt,step)
        call ffdev_space_project(space,step)
        if( k == 1 ) then
            eps = 1d-5
            trial = x+eps*step
            error = dot_product(trial,trial)-1-eps**2*dot_product(step,step)
            if( abs(error) > 1d-14 ) error stop 'second order residual'
            call retract(trial)
            if( abs((x(1)-trial(1))/eps-dot_product(gt,step)) > eps ) error stop 'retracted derivative'
        end if
        old = gt
        trial = x+step
        call retract(trial)
        if( trial(1) < x(1)-1d-14 ) error stop 'energy increase'
        x = trial
        gt = [-1d0,0d0]
        call ffdev_space_project(space,gt)
        if( lbfgs ) call ffdev_geoopt_cst_projected_history_update(memory,space,step,old,gt,1d-14)
    end do
    if( norm2(x-[1d0,0d0]) > 1d-8 .or. norm2(gt) > 1d-9 ) error stop 'circle minimum'

end subroutine circle

! ==============================================================================
! subroutine retract
! ==============================================================================

subroutine retract(x)

    real(DEVDP) :: x(2)
    ! --------------------------------------------
    real(DEVDP) :: correction(2)
    integer     :: k
    ! --------------------------------------------------------------------------

    do k=1,20
        space%jac(:,1) = 2*x
        space%c(1) = dot_product(x,x)-1
        call ffdev_space_factor(space,reason)
        if( reason /= '' ) error stop 'circle factorization'
        if( abs(space%c(1)) < 1d-15 ) return
        call ffdev_space_correction(space,space%c,correction)
        x = x+correction
    end do
    error stop 'circle restoration'

end subroutine retract

end program test_projected
