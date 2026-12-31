! ==============================================================================
! Deterministic SIAReg checks in dimensionless coordinates. Run via siareg.py.
! ==============================================================================
program siareg
    use ffdev_err_siareg
    use ffdev_constants, only: DEVDP
    implicit none
    type(TypeEFTSIAReg) :: r
    type(SIA_PRIOR)     :: fit
    real(DEVDP)         :: b(2,2),z(2),c(2),terms(2)
    ! --------------------------------------------------------------------------

    ! Orthogonal columns have unit VIF. Check both normalized raw penalties.
    b = 0.0d0
    b(1,1) = 1.0d0
    b(2,2) = 0.01d0
    z = [2.0d0,-3.0d0]
    call analyze('ism-l1',b)
    if( any(abs(fit%ism-fit%norms) > 1d-12) ) error stop 'orthogonal ISM'
    if( any(abs(fit%factor-[1.0d0,100.0d0]) > 1d-10) ) error stop 'adaptive weights'
    call check(z,151.0d0)
    call analyze('ism-l2',b)
    call check(z,452.0d0)

    ! A wide matrix has an implicit right-null direction.
    b(1,:) = 1.0d0
    call analyze('ism-l2',b(:1,:))
    if( any(fit%ism /= 0) .or. any(fit%factor /= 1000) ) error stop 'collinear'
    call analyze('spectral-floor',b(:1,:))
    call check([1.0d0,1.0d0],0.0d0)
    call check([1.0d0,-1.0d0],0.04d0)
    call analyze('svd-l2',b(:1,:))
    call check([1.0d0,-1.0d0],1000.0d0)

    ! Removing a compensating active column eliminates support.
    call analyze('ism-l2',b(:,:1),b(:,:1))
    if( fit%rank /= 0 ) error stop 'projection'
    call analyze('ism-l2',b(:,:1))
    if( fit%rank /= 1 ) error stop 'frozen nuisance'

    ! Test numerical rank and cap without evaluating a huge power.
    b = 0.0d0
    b(1,1) = 1.0d0
    r%power = huge(1.0d0)
    call analyze('ism-l2',b)
    if( any(fit%factor /= [1,1000]) ) error stop 'zero column'
    b(2,2) = 1.0d-17
    call analyze('svd-l2',b)
    if( fit%rank /= 1 ) error stop 'near null'
    b(2,2) = 1.0d-10
    call analyze('ism-l2',b)
    if( fit%rank /= 2 .or. fit%factor(2) /= 1000 ) error stop 'cap'
    r%power = 2.0d0

    ! Rank-zero relative and absolute floors, then degenerate singular values.
    b = 0.0d0
    call analyze('ism-l2',b)
    call check(z,6500.0d0)
    call analyze('svd-l2',b)
    call check(z,6500.0d0)
    call analyze('spectral-floor',b)
    call check(z,0.0d0)
    r%threshold_mode = 'absolute'
    call analyze('spectral-floor',b)
    call check(z,0.13d0)
    b(1,:) = [0.6d0,0.8d0]
    b(2,:) = [-0.8d0,0.6d0]
    call analyze('svd-l2',b)
    call check(z,6.5d0)

    ! The floor has neither a mean nor a one-half factor.
    r%threshold_mode = 'relative'
    r%threshold = 0.25d0
    b = 0.0d0
    b(1,1) = 2.0d0
    b(2,2) = 0.1d0
    call analyze('spectral-floor',b)
    call check(z,2.16d0)
    if( abs(fit%sigma(2)**2+fit%factor(2)-0.25d0) > 1d-12 ) error stop 'unit floor'
    if( abs(fit%sigma(2)**2+0.5d0*fit%factor(2)-0.13d0) > 1d-12 ) error stop 'half floor'

contains

! ==============================================================================
! analyze fits method to selected matrix x with optional nuisance columns u.
! ==============================================================================
subroutine analyze(method,x,u)
    character(*),intent(in)          :: method
    real(DEVDP),intent(in)           :: x(:,:)
    real(DEVDP),optional,intent(in)  :: u(:,:)
    ! -------------------------------------------
    real(DEVDP),allocatable          :: selected(:,:),nuisance(:,:)
    ! --------------------------------------------------------------------------
    fit = SIA_PRIOR()
    r%method = method
    selected = x
    allocate(nuisance(size(x,1),0))
    if( present(u) ) nuisance = u
    call ffdev_err_siareg_fit(r,fit,selected,nuisance,epsilon(1.0d0)*2)
end subroutine analyze

! ==============================================================================
! check compares the raw objective at deviation x with expected.
! ==============================================================================
subroutine check(x,expected)
    real(DEVDP),intent(in) :: x(:),expected
    ! --------------------------------------------------------------------------
    call ffdev_err_siareg_terms(r%method,fit,x,c,terms)
    if( .not. (abs(sum(terms)-expected) < 1d-10) ) error stop 'raw objective'
end subroutine check

end program siareg
