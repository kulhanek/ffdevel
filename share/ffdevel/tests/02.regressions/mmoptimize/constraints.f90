! Built and run by constraints.py
program test_constraints

    use ffdev_geometry
    use ffdev_topology
    use ffdev_geoopt
    use ffdev_geoopt_dat
    use ffdev_constraints, only: ffdev_constraints_eval
    use ffdev_geoopt_cst_al, only: ffdev_geoopt_cst_al_eval
    use ffdev_gradient
    use ffdev_gradient_utils
    use ffdev_sia_dat, only: SIA_TYPE
    use ffdev_sia_core, only: ffdev_sia_geometry_response

    implicit none
    type(GEOMETRY)          :: g
    type(TOPOLOGY)          :: top
    type(SIA_TYPE)          :: sia
    real(DEVDP),parameter   :: step = 1.0d-6
    real(DEVDP)             :: jac(12,3),j0(12,3),c(3),cp(3),cm(3),lambda(3),mu(3),grad(3,4),g0(3,4)
    real(DEVDP)             :: plus,minus,energy,x(3,4),errj,errg,physical(3,2),e1,e2
    real(DEVDP),allocatable :: response(:,:)
    integer                 :: i,j,k,side,evals,info,budget
    character(96)           :: reason
    ! --------------------------------------------------------------------------

    call ffdev_geoopt_set_default()
    call ffdev_geoopt_reset_stat_counters()
    call ffdev_topology_init(top)
    top%natoms = 4
    top%nb_params_update = .false.
    top%nbonds = 1
    top%nbond_types = 1
    allocate(top%bonds(1),top%bond_types(1))
    top%bonds(1) = BOND(1,2,1)
    top%bond_types(1)%d0 = 1.0d0
    top%bond_types(1)%k = 100.0d0
    call ffdev_geometry_init(g)
    g%natoms = 4
    allocate(g%crd(3,4),g%grd(3,4),g%rst(3))
    g%nrst = 3
    do i=1,3
        allocate(g%rst(i)%ai(i+1))
        g%rst(i)%ai = [(j,j=1,i+1)]
    end do
    g%rst%cvtype = ['B','A','D']
    lambda = [-3.5d0,6.1d0,-4.2d0]
    mu = [70.0d0,180.0d0,110.0d0]
    evals = 0
    errj = 0
    errg = 0
    do side=-1,1
        ! The central difference at side=0 straddles the representation boundary.
        x = reshape([0.3d0,1.3d0,0.0d0, 0.2d0,0.0d0,0.0d0, 1.5d0,0.0d0,0.0d0, 1.9d0,-1.6d0,side*0.02d0],[3,4])
        g%crd = x
        g%rst%trg_value = [1.4d0,1.7d0,merge(-179.0d0,179.0d0,side>0)*DEV_D2R]
        call evaluate(c,energy)
        j0 = jac
        g0 = grad
        do i=1,4
            do j=1,3
                g%crd(j,i) = x(j,i)+step
                call evaluate(cp,plus)
                g%crd(j,i) = x(j,i)-step
                call evaluate(cm,minus)
                g%crd(j,i) = x(j,i)
                k = 3*(i-1)+j
                errj = max(errj,maxval(abs((cp-cm)/(2*step)-j0(k,:))))
                errg = max(errg,abs((plus-minus)/(2*step)-g0(j,i)))
            end do
        end do
        call evaluate(c,energy)
        g%rst%trg_value = g%rst%value
        call evaluate(c,energy)
        if( maxval(abs(grad-g%grd)) < 1 ) error stop 'missing linear term'
        if( maxval(abs(reshape(grad-g%grd,[12])-matmul(jac,lambda))) > 1.0d-10 ) error stop 'wrong linear term'
    end do
    ! A discontinuous trial is rejected before the physical gradient call.
    g%rst(3)%trg_value = g%rst(3)%value - 3.0d0
    i = evals
    call ffdev_geoopt_cst_al_eval(top,g,lambda,mu,c,jac,energy,grad,evals,reason,[0.0d0,0.0d0,-3.0d0])
    if( index(reason,'branch cut') == 0 .or. evals /= i ) error stop 'discontinuous trial'
    print *, 'Maximum Jacobian and AL gradient errors',errj,errg
    if( errj > 1.0d-8 .or. errg > 1.0d-7 ) error stop 'derivatives'
    g%crd(:,1) = g%crd(:,2) + [1.0d0,1.0d-12,0.0d0]
    call ffdev_constraints_eval(g,c,jac,reason)
    if( reason == '' ) error stop 'linear angle'
    call ffdev_geometry_destroy(g)

    ! A single displaced harmonic bond with a fixed penalty contracts by 1/2.
    top%natoms = 2
    g%natoms = 2
    g%nrst = 1
    allocate(g%crd(3,2),g%grd(3,2),g%rst(1),g%rst_grd(3,2))
    allocate(g%rst(1)%ai(2))
    g%rst(1)%ai = [1,2]
    g%rst(1)%cvtype = 'B'
    g%rst(1)%trg_value = 1.2d0
    RstMode = RSTMODE_CONSTRAINTS
    ALMuMax = ALMu
    MaxG = 1.0d-8
    MaxRMSG = 1.0d-8
    do i=1,4
        ALMaxIter = i
        call solve_bond()
        if( .not. g%trg_crd_optfailed ) error stop 'outer budget'
        if( abs(g%rst(1)%value-1.2d0+0.2d0*0.5d0**i) > 1.0d-9 ) error stop 'multiplier sign or contraction'
    end do
    if( NumberOfRuns /= 4 .or. NumberOfFailedRuns /= 4 ) error stop 'run counts'
    ALMaxIter = 40
    ALTol = 1.0d-8
    call ffdev_geoopt_reset_stat_counters()
    call solve_bond(6)
    if( .not. g%exact_constraints .or. abs(g%rst(1)%value-1.2d0) > ALTol(1) ) error stop 'bond solution'
    sia%ids = [1]
    sia%column = [1]
    budget = int(NumberOfGrdEvals)
    if( abs(g%grd(1,2)-20.0d0) > 1.0d-6 ) error stop 'physical force at constrained minimum'
    call ffdev_sia_geometry_response(sia,top,g,response,info)
    if( info /= 0 ) error stop 'fixed bond response'
    if( any(response /= 0.0d0) ) error stop 'fixed bond moved'
    NOptSteps = budget-1
    call solve_bond()
    if( .not. g%trg_crd_optfailed .or. g%exact_constraints ) error stop 'budget failed'
    if( NumberOfGrdEvals /= 2*budget-1 ) error stop 'evaluation count'
    NOptSteps = budget
    call solve_bond()
    if( g%trg_crd_optfailed .or. NumberOfGrdEvals /= 3*budget-1 ) error stop 'last evaluation'
    NOptSteps = 5000
    do i=-1,1,2
        g%rst(1)%trg_value = 1.2d0 + i*0.001d0
        call solve_bond()
        if( g%trg_crd_optfailed .or. abs(g%rst(1)%value-g%rst(1)%trg_value) > ALTol(1) ) error stop 'changed target'
        if( i == -1 ) e1 = g%total_ene
        if( i == 1 ) e2 = g%total_ene
    end do
    if( abs((e2-e1)/0.002d0-20.0d0) > 1.0d-4 ) error stop 'target energy derivative'
    CstMode = CONSTRAINTS_PC
    NOptSteps = 1
    do j=0,1
        OptimizationMethod = j
        do i=-1,1
            g%rst(1)%trg_value = 1.2d0+i*0.001d0
            call solve_bond()
            if( .not. g%exact_constraints .or. abs(g%rst(1)%value-g%rst(1)%trg_value) > 1d-12 ) error stop 'restored bond'
            if( i == -1 ) e1 = g%total_ene
            if( i == 1 ) e2 = g%total_ene
        end do
        if( abs((e2-e1)/0.002d0-20.0d0) > 1d-8 ) error stop 'projected target derivative'
        call ffdev_sia_geometry_response(sia,top,g,response,info)
        if( info /= 0 ) error stop 'fixed bond response'
        if( any(response /= 0.0d0) ) error stop 'fixed bond moved'
    end do
    NOptSteps = 5000
    ! Compare a stiff restraint on the same minimum branch.
    RstMode = RSTMODE_RESTRAINTS
    DIS_FC = 1.0d6
    call solve_bond()
    if( g%exact_constraints .or. abs(g%rst(1)%trg_value-norm2(g%crd(:,2)-g%crd(:,1))) > 3.0d-5 ) error stop 'stiff bond'

contains

! ==============================================================================
! subroutine evaluate
! ==============================================================================

subroutine evaluate(residual,value)

    real(DEVDP) :: residual(3),value
    ! --------------------------------------------------------------------------

    call ffdev_geoopt_cst_al_eval(top,g,lambda,mu,residual,jac,value,grad,evals,reason)
    if( reason /= '' ) error stop 'invalid AL evaluation'

end subroutine evaluate

! ==============================================================================
! subroutine solve_bond
! ==============================================================================

subroutine solve_bond(output)

    integer,optional :: output
    ! --------------------------------------------
    real(DEVDP)      :: target
    integer          :: fout
    ! --------------------------------------------------------------------------

    target = g%rst(1)%trg_value
    g%crd = 0.0d0
    g%crd(1,2) = 1.4d0
    g%rst_grd = 123.0d0
    g%rst_energy = 123.0d0
    fout = 0
    if( present(output) ) fout = output
    call ffdev_geoopt_run(fout,top,g)
    if( .not. g%trg_crd_optimized .or. g%rst(1)%trg_value /= target ) error stop 'attempt flags or target'
    if( RstMode == RSTMODE_RESTRAINTS ) return
    if( g%rst_energy /= 0 .or. any(g%rst_grd /= 0) ) error stop 'stale restraints'
    physical = g%grd
    energy = g%total_ene
    call ffdev_gradient_all(top,g)
    if( any(g%grd /= physical) .or. g%total_ene /= energy ) error stop 'inconsistent physical state'

end subroutine solve_bond

end program test_constraints
