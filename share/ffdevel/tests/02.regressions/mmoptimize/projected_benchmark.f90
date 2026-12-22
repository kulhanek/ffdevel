program projected_benchmark

    use ffdev_geometry
    use ffdev_topology
    use ffdev_geoopt
    use ffdev_geoopt_dat
    use ffdev_constraints
    use ffdev_constraint_space
    use ffdev_gradient
    use ffdev_gradient_utils
    use ieee_arithmetic

    implicit none
    type(GEOMETRY)          :: g
    type(TOPOLOGY)          :: top
    type(CV_SPACE)          :: space
    real(DEVDP),allocatable :: grad(:),gt(:),lambda(:),values(:),targets(:),input(:,:)
    real(DEVDP)             :: energy,dist,maxang
    integer                 :: i,n,j
    integer(8)              :: start,finish,rate
    character(96)           :: reason
    ! --------------------------------------------------------------------------

    call ffdev_geoopt_set_default()
    call ffdev_topology_init(top)
    call ffdev_topology_load(top,'sys.stop')
    call ffdev_geometry_init(g)
    call ffdev_geometry_load_point(g,'in.pts')
    call ffdev_gradient_allocate(g)
    call ffdev_topology_finalize_setup(top)
    n = 3*g%natoms
    input = g%crd
    targets = g%rst%trg_value
    allocate(lambda(g%nrst))
    call ffdev_space_init(space,n,1.0d0/merge(ProjTol(1),ProjTol(2),g%rst%cvtype == 'B'))
    do i=1,6
        call ffdev_geoopt_reset_stat_counters()
        g%crd = input
        g%rst%trg_value = targets
        NOptSteps = 20000
        OutSamples = 20000
        RstMode = merge(RSTMODE_CONSTRAINTS,RSTMODE_RESTRAINTS,i > 1)
        CstMode = merge(CONSTRAINTS_PC,CONSTRAINTS_AL,i > 2)
        OptimizationMethod = merge(MINIMIZATION_STEEPEST_DESCENT,MINIMIZATION_LBFGS,i == 3)
        if( i == 5 ) NOptSteps = 2
        if( i == 6 ) then
            ProjRestoreMaxIter = 1
            ProjRestoreMaxStep = 1.0d-7
        end if
        write(6,'(a,i0)') 'METHOD ',i
        call system_clock(start,rate)
        call ffdev_geoopt_run(6,top,g)
        flush(6)
        call system_clock(finish)
        if( NumberOfRuns /= 1 .or. NumberOfFailedRuns /= merge(1,0,g%trg_crd_optfailed) ) error stop 'counts'
        if( NumberOfGrdEvals > NOptSteps ) error stop 'MM budget'
        if( g%exact_constraints .neqv. (RstMode == RSTMODE_CONSTRAINTS .and. .not. g%trg_crd_optfailed) ) error stop 'flags'
        if( any(g%rst%trg_value /= targets) ) error stop 'target mutation'
        if( RstMode == RSTMODE_CONSTRAINTS .and. (any(g%rst_grd /= 0) .or. g%rst_energy /= 0) ) error stop 'restraint state'
        grad = reshape(g%grd,[n])
        energy = g%total_ene
        values = g%rst%value
        call ffdev_gradient_all(top,g)
        if( .not. all(ieee_is_finite(grad)) .or. .not. ieee_is_finite(energy) ) error stop 'nonfinite'
        if( RstMode == RSTMODE_CONSTRAINTS ) then
            if( abs(energy-g%total_ene) > 1.0d-10 .or. maxval(abs(grad-reshape(g%grd,[n]))) > 1.0d-10 ) &
                error stop 'physical fields'
        end if
        call ffdev_constraints_eval(g,space%c,space%jac,reason)
        if( reason /= '' ) error stop 'CV'
        if( RstMode == RSTMODE_CONSTRAINTS .and. maxval(abs(values-g%rst%value)) > 1.0d-10 ) error stop 'actual CV'
        call ffdev_space_factor(space,reason)
        if( reason /= '' ) error stop 'SVD'
        grad = reshape(g%grd,[n])
        gt = grad
        call ffdev_space_project(space,gt)
        call ffdev_space_multipliers(space,grad,lambda)
        if( maxval(abs(grad+matmul(space%jac,lambda)-gt)) > 1.0d-8 ) error stop 'KKT'
        dist = max(0.0d0,maxval(abs(space%c),mask=g%rst%cvtype == 'B'))
        maxang = max(0.0d0,maxval(abs(space%c),mask=g%rst%cvtype /= 'B'))
        write(6,'(a,3(1x,i0),*(1x,es23.14))') 'RESULT',NumberOfFailedRuns,NumberOfGrdEvals,space%rank, &
            real(finish-start,DEVDP)/rate,g%total_ene,norm2(gt)/sqrt(real(n,DEVDP)),maxval(abs(gt)),dist,maxang, &
            space%sig(1)/space%sig(space%rank)
        write(6,'(a,*(1x,es23.14))') 'XYZ',g%crd
        write(6,'(a,*(1x,es23.14))') 'MULT',lambda
        write(6,'(a,*(1x,es23.14))') 'NORMAL',gt-grad
        if( g%natoms == 8 .and. g%nrst == 3 .and. i <= 4 ) then
            ! Reuse the fitting API and geometry, resetting coordinates for a matched workload.
            call ffdev_geoopt_reset_stat_counters()
            call system_clock(start)
            do j=1,5
                g%crd = input
                call ffdev_geoopt_run(0,top,g)
                if( g%trg_crd_optfailed ) error stop 'repeat failed'
                if( abs(energy-g%total_ene) > 1d-9 ) error stop 'repeat energy'
            end do
            call system_clock(finish)
            write(6,'(a,i0,es16.7)') 'REPEAT ',NumberOfGrdEvals,real(finish-start,DEVDP)/rate
        end if
    end do

end program projected_benchmark
