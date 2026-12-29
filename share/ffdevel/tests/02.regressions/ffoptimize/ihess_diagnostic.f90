! Read two triatomic Cartesian fixtures from stdin (Angstrom, kcal/mol).
! Exercise the real projection and reporting paths without a force field.
program test_ihess_diagnostic

    use ffdev_hessian_utils
    use ffdev_geometry
    use ffdev_topology
    use ffdev_jacobian
    use ffdev_ihess_diagnostic

    implicit none
    type(TOPOLOGY)    :: top
    type(GEOMETRY)    :: geo
    type(IHESS_STATS) :: stats(2)
    real(DEVDP)       :: jac(9,3),inverse(3,9),coeff(3),d,x(3,4),v(12)
    real(DEVDP)       :: crd(3,3),grd(3,3),hess(3,3,3,3),raw(3)
    logical           :: valid
    integer           :: i,j
    ! --------------------------------------------------------------------------

    call ffdev_topology_init(top)
    call ffdev_geometry_init(geo)
    top%natoms = 3
    top%nbonds = 2
    top%nangles = 1
    top%ndihedrals = 0
    allocate(top%bonds(2),top%angles(1))
    top%bonds%ai = [1,2]
    top%bonds%aj = [2,3]
    top%bonds%bt = 1
    top%angles(1)%ai = 1
    top%angles(1)%aj = 2
    top%angles(1)%ak = 3
    top%angles(1)%at = 1
    geo%natoms = 3
    geo%trg_crd_loaded = .true.
    geo%trg_grd_loaded = .true.
    geo%trg_hess_loaded = .true.
    allocate(geo%trg_crd(3,3),geo%trg_grd(3,3),geo%trg_hess(3,3,3,3))
    allocate(geo%crd(3,3),geo%grd(3,3),geo%hess(3,3,3,3))
    read(*,*) geo%trg_crd,geo%trg_grd,geo%trg_hess
    read(*,*) geo%crd,geo%grd,geo%hess
    call ffdev_hessian_allocate_trg_ihess(top,geo)
    call ffdev_hessian_calc_trg_ihess(top,geo)
    call ffdev_hessian_calc_ihess(top,geo)

    ! Compare all three step sizes to independent Cartesian differences.
    call ffdev_jacobian_calc_all(top,geo%crd,jac)
    call ffdev_jacobian_inverse(jac,inverse)
    coeff = matmul(inverse,reshape(geo%grd,[9]))
    do i=1,3
        do j=-1,1
            call ffdev_ihess_diagnostic_diagonal(top,geo%crd,inverse(i,:),coeff,1.0d-4*2.0d0**j,d,valid)
            if( .not. valid ) error stop
            write(*,*) 'stepcheck',i,j,d
        end do
    end do

    ! The target gradient is normal to the angle constraint.
    geo%nrst = 1
    allocate(geo%rst(1))
    allocate(geo%rst(1)%ai(3))
    geo%rst(1)%ai = [1,2,3]
    geo%rst(1)%cvtype = 'A'
    geo%rst(1)%value = 1.2d0
    crd = geo%crd
    grd = geo%grd
    hess = geo%hess
    raw = [geo%ihess_bonds,geo%ihess_angles]
    do i=1,2
        call ffdev_ihess_diagnostic_point(top,geo,i == 2,.false.,'both',1.0d0,stats)
    end do
    if( any(crd /= geo%crd) .or. any(grd /= geo%grd) .or. any(hess /= geo%hess) ) error stop
    if( any(raw /= [geo%ihess_bonds,geo%ihess_angles]) .or. geo%rst(1)%value /= 1.2d0 ) error stop

    ! Zero-weight points are skipped. A verified stationary free MM structure
    ! has zero constraint correction even when QM provenance is unknown.
    call ffdev_ihess_diagnostic_point(top,geo,.true.,.false.,'both',0.0d0,stats)
    if( any(stats%eligible /= 3) ) error stop
    geo%nrst = 0
    geo%trg_crd_optimized = .true.
    geo%trg_crd_optfailed = .false.
    geo%grd = 0.0d0
    call ffdev_ihess_diagnostic_point(top,geo,.true.,.false.,'constraints',1.0d0,stats)
    if( stats(2)%paired /= 3 ) error stop
    geo%grd = grd
    geo%nrst = 1

    ! Invalid dimensions must invalidate only the affected side.
    deallocate(geo%trg_hess,geo%crd)
    allocate(geo%trg_hess(3,2,3,2),geo%crd(3,2))
    call ffdev_ihess_diagnostic_point(top,geo,.true.,.false.,'full',1.0d0,stats)
    if( stats(1)%paired /= 3 ) error stop

    ! Cross the signed torsion branch cut, then collapse one of its planes.
    top%natoms = 4
    deallocate(geo%rst(1)%ai)
    allocate(geo%rst(1)%ai(4))
    geo%rst(1)%ai = [1,2,3,4]
    geo%rst(1)%cvtype = 'D'
    x(:,1) = [0.0d0,1.0d0,0.0d0]
    x(:,2) = 0.0d0
    x(:,3) = [1.0d0,0.0d0,0.0d0]
    x(:,4) = [1.0d0,-1.0d0,1.0d-8]
    v = 0.0d0
    v(11:12) = 1.0d0
    call ffdev_ihess_diagnostic_diagonal(top,x,v,[1.0d0],1.0d-4,d,valid,geo%rst)
    ! Locally phi = pi - atan((1e-8+t)/(1-t)).
    if( .not. valid .or. abs(d+2.0d0) > 1.0d-6 ) error stop
    x(2,1) = 1.0d-8
    x(1,1) = 0.5d0
    call ffdev_ihess_diagnostic_diagonal(top,x,v,[1.0d0],1.0d-4,d,valid,geo%rst)
    if( valid ) error stop

end program test_ihess_diagnostic
