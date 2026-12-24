! Run from the project root after an in-tree shared library build:
! gfortran -fopenmp -I src/lib/ffdevel share/ffdevel/tests/sia_geometry.f90 -Llib -lffdevel -Wl,-rpath,$PWD/lib -o /tmp/sia_geometry
! /tmp/sia_geometry
program test_sia_geometry

    use ffdev_geometry
    use ffdev_restraints
    use ffdev_geometry_utils, only: ffdev_geometry_utils_get_rmsd
    use ffdev_topology, only: ffdev_topology_init
    use ffdev_topology_dat, only: TOPOLOGY, BOND
    use ffdev_geoopt, only: ffdev_geoopt_run, ffdev_geoopt_set_default
    use ffdev_sia_dat, only: SIA_TYPE
    use ffdev_sia_core, only: ffdev_sia_geometry_response
    implicit none

    type(GEOMETRY)              :: g
    type(TOPOLOGY)              :: top
    type(SIA_TYPE)              :: sia
    real(DEVDP),parameter       :: step = 1.0d-5
    real(DEVDP)                 :: h(3,4,3,4),num(3,4,3,4),x(3,4),ref(3,4),grad(12)
    real(DEVDP)                 :: plus,minus,delta,analytic,base(3,2)
    real(DEVDP),allocatable     :: response(:,:)
    integer                     :: i,j,k,info,z(4),nr

    ! Nonzero deviations exercise the curvature of the CVs as well as
    ! the outer product of their gradients. Include a wrapped torsion.
    x = reshape([0.1d0,1.3d0,0.2d0, 0.2d0,0.3d0,0.4d0, 1.5d0,0.4d0,0.1d0, 1.9d0,1.6d0,1.2d0],[3,4])
    g%natoms = 4
    allocate(g%crd(3,4),g%rst(3))
    g%crd = x
    g%nrst = 3
    do i=1,3
        allocate(g%rst(i)%ai(i+1))
        g%rst(i)%ai = [(j,j=1,i+1)]
    end do
    g%rst%cvtype = ['B','A','D']
    g%rst%trg_value = [1.4d0,1.7d0,5.4d0]
    call ffdev_restraints_get_hessian(g,h,info)
    if( info /= 0 ) error stop 'unexpected singular restraint'
    do i=1,4
        do j=1,3
            g%crd(j,i) = x(j,i)+step
            call ffdev_restraints_get_penalty(g)
            num(:,:,j,i) = g%rst_grd
            g%crd(j,i) = x(j,i)-step
            call ffdev_restraints_get_penalty(g)
            num(:,:,j,i) = (num(:,:,j,i)-g%rst_grd)/(2*step)
            g%crd(j,i) = x(j,i)
        end do
    end do
    print *, 'Maximum restraint Hessian error',maxval(abs(num-h))
    if( maxval(abs(num-h)) > 1.0d-5 ) error stop 'restraint Hessian'

    ! A collinear angle has no unique Cartesian derivative.
    g%crd(:,1) = [0.0d0,0.0d0,0.0d0]
    g%crd(:,2) = [1.0d0,0.0d0,0.0d0]
    g%crd(:,3) = [2.0d0,0.0d0,0.0d0]
    call ffdev_restraints_get_hessian(g,h,info)
    if( info /= 2 ) error stop 'singular angle not identified'
    g%crd = x

    z = [6,7,8,1]
    ref = x(:,[2,3,4,1])
    delta = ffdev_geometry_utils_get_rmsd(4,z,ref,x,.false.,grad)
    do i=1,4
        do j=1,3
            g%crd(j,i) = x(j,i)+step
            plus = ffdev_geometry_utils_get_rmsd(4,z,ref,g%crd,.false.)
            g%crd(j,i) = x(j,i)-step
            minus = ffdev_geometry_utils_get_rmsd(4,z,ref,g%crd,.false.)
            g%crd(j,i) = x(j,i)
            if( abs(grad(3*i-3+j)-(plus-minus)/(2*step)) > 1.0d-7 ) error stop 'RMSD derivative'
        end do
    end do

    ! Optimize a diatomic with and without a competing distance restraint.
    ! The two parameters are the equilibrium length and force constant.
    call ffdev_geoopt_set_default()
    call ffdev_topology_init(top)
    top%natoms = 2
    top%nbonds = 1
    top%nbond_types = 1
    top%nnb_types = 0
    top%nb_params_update = .false.
    allocate(top%atoms(2),top%bonds(1),top%bond_types(1))
    top%bonds(1) = BOND(1,2,1)
    top%bond_types(1)%prm_d0 = 1
    top%bond_types(1)%prm_k = 2
    sia%column = [1,2]
    sia%ids = [1,2]
    deallocate(g%crd,g%rst_grd)
    g%natoms = 2
    allocate(g%crd(3,2),g%grd(3,2))
    do nr=0,1
        g%nrst = nr
        g%crd = 0.0d0
        g%crd(1,2) = 1.6d0
        call optimize(1.0d0,400.0d0,delta)
        base = g%crd
        call ffdev_sia_geometry_response(sia,top,g,response,info)
        if( info /= 0 ) error stop 'geometry response'
        do k=1,2
            delta = merge(0.01d0,1.0d0,k==1)
            g%crd = base
            g%crd(1,2) = g%crd(1,2)+0.05d0
            call optimize(1.0d0+merge(delta,0.0d0,k==1),400.0d0+merge(delta,0.0d0,k==2),plus)
            g%crd = base
            g%crd(1,2) = g%crd(1,2)+0.05d0
            call optimize(1.0d0-merge(delta,0.0d0,k==1),400.0d0-merge(delta,0.0d0,k==2),minus)
            analytic = response(4,k)-response(1,k)
            print *, 'Restraints, parameter, response, reoptimized derivative',nr,k,analytic,(plus-minus)/(2*delta)
            if( abs(analytic-(plus-minus)/(2*delta)) > 1.0d-8 ) error stop 'relaxed bond derivative'
        end do
    end do

    ! An unstable or flat internal mode must not yield an apparent response.
    g%nrst = 0
    top%bond_types(1)%k = -400.0d0
    call ffdev_sia_geometry_response(sia,top,g,response,info)
    if( info /= -3 .or. allocated(response) ) error stop 'negative curvature'
    top%bond_types(1)%k = 0.0d0
    call ffdev_sia_geometry_response(sia,top,g,response,info)
    if( info /= -4 .or. allocated(response) ) error stop 'no positive modes'

    call check_constrained_triangle()
    call check_special_penalties()
    print *, 'Geometry SIA checks passed.'

contains

    ! ==========================================================================
    ! subroutine check_constrained_triangle
    ! ==========================================================================

    subroutine check_constrained_triangle()

        implicit none
        type(TOPOLOGY)          :: triangle
        type(GEOMETRY)          :: geo
        real(DEVDP)             :: dx(3,3),unit(3)
        integer                 :: r
        ! ----------------------------------------------------------------------

        ! The stretched base carries a nonzero multiplier. Its curvature
        ! must cancel so the free sides follow their own equilibrium lengths.
        call ffdev_topology_init(triangle)
        triangle%natoms = 3
        triangle%nbonds = 3
        triangle%nbond_types = 3
        triangle%nnb_types = 0
        triangle%nb_params_update = .false.
        allocate(triangle%atoms(3),triangle%bonds(3),triangle%bond_types(3))
        triangle%bonds = [BOND(1,2,1),BOND(1,3,2),BOND(2,3,3)]
        triangle%bond_types%k = 100.0d0
        triangle%bond_types%d0 = [1.0d0,1.0d0,1.0d0]
        triangle%bond_types(1)%prm_d0 = 1
        triangle%bond_types(2)%prm_d0 = 2
        geo%natoms = 3
        geo%exact_constraints = .true.
        allocate(geo%crd(3,3),geo%rst(2))
        geo%crd(:,1) = [-0.6d0,0.0d0,0.0d0]
        geo%crd(:,2) = [ 0.6d0,0.0d0,0.0d0]
        geo%crd(:,3) = [ 0.0d0,0.8d0,0.0d0]
        ! Repeating the constraint must leave the response unchanged.
        do r=1,2
            geo%nrst = r
            allocate(geo%rst(r)%ai(2))
            geo%rst(r)%ai = [1,2]
            geo%rst(r)%cvtype = 'B'
            geo%rst(r)%trg_value = 1.2d0
            call ffdev_sia_geometry_response(sia,triangle,geo,response,info)
            if( info /= 0 ) error stop 'triangle response'
            if( maxval(abs(response(:,1))) > 1.0d-8 ) error stop 'fixed base parameter'
            dx = reshape(response(:,2),[3,3])
            if( abs(dx(1,2)-dx(1,1)) > 1.0d-8 ) error stop 'base constraint'
            unit = geo%crd(:,3)-geo%crd(:,1)
            if( abs(dot_product(unit,dx(:,3)-dx(:,1))-1.0d0) > 1.0d-8 ) error stop 'free side'
            unit = geo%crd(:,3)-geo%crd(:,2)
            if( abs(dot_product(unit,dx(:,3)-dx(:,2))) > 1.0d-8 ) error stop 'opposite side'
        end do

    end subroutine check_constrained_triangle

    ! Check the direct phase term and the interfragment switch independently
    ! of the response solver using known Cartesian response columns.
    subroutine check_special_penalties()

        use ffdev_err_impropers, only: TypeEFTImpropers
        use ffdev_err_nbdists, only: TypeEFTNBDists
        use ffdev_targetset_dat, only: nsets,sets
        use ffdev_parameters_dat, only: params,nparams,REALM_IMPR_G
        use ffdev_sia_dat, only: sia_cache
        use ffdev_topology_dat, only: DIHEDRAL

        type(TypeEFTImpropers) :: impr
        type(TypeEFTNBDists)   :: nb
        integer                :: saved
        real(DEVDP)            :: direction(3)

        nsets = 1
        nparams = 1
        allocate(sets(1),params(1),sia_cache(1))
        params(1)%enabled = .true.
        params(1)%identity = 0
        params(1)%realm = REALM_IMPR_G
        params(1)%pn = 0
        sets(1)%ngeos = 1
        sets(1)%isref = .false.
        allocate(sets(1)%geo(1),sia_cache(1)%geo(1))
        associate(t => sets(1)%top,point => sets(1)%geo(1),resp => sia_cache(1)%geo(1))
            t%natoms = 4
            t%nimpropers = 1
            allocate(t%impropers(1),t%improper_types(1))
            t%impropers(1) = DIHEDRAL(1,2,3,4,1)
            t%improper_types(1)%prm_g = 1
            t%improper_types(1)%ffoptactive = .true.
            point%natoms = 4
            point%weight = 4.0d0
            point%trg_crd_optimized = .true.
            point%trg_crd_optfailed = .false.
            point%trg_crd_loaded = .true.
            allocate(point%crd(3,4),point%trg_crd(3,4),resp%dxdp(12,1))
            point%crd = x
            point%trg_crd = ref
            resp%dxdp = 0.0d0
            saved = DEV_OUT
            open(newunit=DEV_OUT,status='scratch')
            call impr%init_errfce()
            call impr%set_title_errfce()
            impr%LockToPhase = .true.
            call impr%print_sia_summary_errfce()
            if( impr%SIAInfo%normalizer /= point%weight ) error stop 'improper penalty denominator'
            if( abs(norm2(impr%SIAInfo%rows)-sqrt(point%weight)*DEV_R2D) > 1.0d-9 ) error stop 'locked improper phase'

            t%nfragments = 2
            t%nb_size = 1
            allocate(t%atoms(4),t%nb_list(1))
            t%atoms%frgid = [1,1,2,2]
            t%nb_list(1)%ai = 1
            t%nb_list(1)%aj = 4
            direction = x(:,4)-x(:,1)
            resp%dxdp(10:12,1) = direction/norm2(direction)
            call nb%init_errfce()
            call nb%set_title_errfce()
            call nb%print_sia_summary_errfce()
            if( abs(norm2(nb%SIAInfo%rows)/sqrt(nb%SIAInfo%normalizer)-2.0d0) > 1.0d-9 ) error stop 'interfragment weight'
            close(DEV_OUT)
            DEV_OUT = saved
        end associate
    end subroutine check_special_penalties


    subroutine optimize(d0,fc,distance)
        real(DEVDP),intent(in)  :: d0,fc
        real(DEVDP),intent(out) :: distance
        top%bond_types(1)%d0 = d0
        top%bond_types(1)%k = fc
        call ffdev_geoopt_run(0,top,g)
        if( g%trg_crd_optfailed ) error stop 'optimization failed'
        distance = norm2(g%crd(:,2)-g%crd(:,1))
    end subroutine optimize

end program test_sia_geometry
