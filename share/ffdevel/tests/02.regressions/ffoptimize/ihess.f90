! Run with a simplified topology and XYZ file. A third argument enables GBSA.
program ihess

    use ffdev_hessian
    use ffdev_hessian_utils
    use ffdev_jacobian
    use ffdev_gradient
    use ffdev_gradient_utils
    use ffdev_energy
    use ffdev_topology
    use ffdev_geometry
    use ffdev_amber_gbsa
    use ffdev_timers

    implicit none
    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo
    type(AMBERGBSAType),target :: solvent
    character(MAX_PATH)     :: path
    real(DEVDP),allocatable :: parts(:,:,:,:,:),hess(:,:,:,:),grd(:,:),crd(:,:),diag(:),delta(:)
    real(DEVDP)             :: step,base(HC_COUNT),num(HC_COUNT),exact(HC_COUNT),energy
    real(DEVDP),allocatable :: jac(:,:),ijac(:,:),matrix(:,:)
    real(DEVDP)             :: value
    integer                 :: i,j,a,b,c,d,n,s,m
    ! --------------------------------------------------------------------------

    call ffdev_timers_init_top
    call ffdev_timers_init
    call get_command_argument(1,path)
    call ffdev_topology_init(top)
    call ffdev_topology_load(top,path)
    call get_command_argument(2,path)
    call ffdev_geometry_init(geo)
    call ffdev_geometry_load_xyz(geo,path)
    if( command_argument_count() == 3 ) then
        call solvent%init_solvene()
        solvent%gbsa = 1
        allocate(SolventList(1))
        SolventList(1)%Solvent => solvent
        top%solvent_id = 1
    end if
    ele_qscale = 0.83d0
    glb_iscee = 0.72d0
    glb_iscnb = 0.68d0
    call ffdev_topology_finalize_setup(top)
    do i=1,top%ndihedral_types
        top%dihedral_types(i)%inv_scee = 0.71d0
        top%dihedral_types(i)%inv_scnb = 0.42d0
    end do
    call ffdev_gradient_allocate(geo)
    call ffdev_hessian_allocate(geo)
    geo%crd(1,1) = geo%crd(1,1) + 0.07d0
    n = top%natoms
    allocate(hess(3,n,3,n),grd(3,n),crd(3,n))
    call ffdev_hessian_all(top,geo)
    hess = geo%hess
    grd = geo%grd
    crd = geo%crd
    energy = geo%total_ene
    call ffdev_hessian_calc_ihess(top,geo)
    diag = [geo%ihess_bonds,geo%ihess_angles]
    call ffdev_hessian_project_parts(top,geo)
    if( any(hess /= geo%hess) .or. any(grd /= geo%grd) .or. any(crd /= geo%crd) ) error stop 'state changed'
    if( energy /= geo%total_ene ) error stop 'energy changed'
    delta = abs(sum(geo%ihess_parts,dim=2)-diag)
    print *, 'Maximum projected error',maxval(delta)
    if( any(delta > 1.0d-8*(1+sum(abs(geo%ihess_parts),dim=2))) ) error stop 'projection'
    if( minval(geo%ihess_parts) >= 0 ) error stop 'missing negative terms'

    call ffdev_hessian_all(top,geo,parts=parts)
    print *, 'Maximum Cartesian error',maxval(abs(sum(parts,dim=5)-hess))
    if( any(abs(sum(parts,dim=5)-hess) > 1.0d-8*(1+sum(abs(parts),dim=5))) ) error stop 'Cartesian sum'
    ! Check each diagonal directly as a quadratic form in the full redundant basis.
    m = top%nbonds + top%nangles + top%ndihedrals
    if( m <= 3*n-6 ) error stop 'expected redundant coordinates'
    allocate(jac(3*n,m),ijac(m,3*n),matrix(3*n,3*n))
    call ffdev_jacobian_calc_all(top,geo%crd,jac)
    call ffdev_jacobian_inverse(jac,ijac)
    call check_corrections()
    call check_sensitivities()
    do c=1,HC_COUNT
        matrix = reshape(parts(:,:,:,:,c),shape(matrix))
        do i=1,size(diag)
            value = dot_product(ijac(i,:),matmul(matrix,ijac(i,:)))
            if( abs(value-geo%ihess_parts(i,c)) > 1.0d-8*(1+abs(value)) ) error stop 'component projection'
        end do
    end do
    call ffdev_gradient_all(top,geo)
    if( maxval(abs(geo%grd-grd)) > 1.0d-8 ) error stop 'gradient mismatch'
    if( abs(geo%total_ene-energy) > 1.0d-8 ) error stop 'energy mismatch'
    if( top%solvent_id == 0 ) then
        if( any(parts(:,:,:,:,HC_SOLELE:HC_SOLNP) /= 0) ) error stop 'unexpected solvent'
        do i=1,HC_DIS
            if( i == HC_IMPROPER ) cycle
            if( maxval(abs(parts(:,:,:,:,i))) == 0 ) error stop 'inactive component'
        end do
    else
        if( maxval(abs(parts(:,:,:,:,HC_SOLELE))) == 0 ) error stop 'missing GB'
        if( maxval(abs(parts(:,:,:,:,HC_SOLNP))) == 0 ) error stop 'missing SA'
    end if

    ! Second differences of individual energies, including mixed partials.
    base = energies(0,0,0.0d0,0.0d0)
    do i=1,3*n
        a = mod(i-1,3)+1
        b = (i-1)/3+1
        do j=1,i
            c = mod(j-1,3)+1
            d = (j-1)/3+1
            exact = parts(a,b,c,d,:)
            if( any(abs(exact-parts(c,d,a,b,:)) > 1.0d-8*(1+abs(exact))) ) error stop 'symmetry'
            do s=1,3
                step = 4.0d-4/s
                if( i == j ) then
                    num = (energies(i,0,step,0.0d0)-2*base+energies(i,0,-step,0.0d0))/step**2
                else
                    num = (energies(i,j,step,step)-energies(i,j,-step,step) &
                         - energies(i,j,step,-step)+energies(i,j,-step,-step))/(4*step**2)
                end if
                if( any(abs(num-exact) > 1.0d-4*(1+abs(exact))) ) then
                    print *, i,j,step
                    print '(a,2es20.10)',(HC_LABEL(c),exact(c),num(c),c=1,HC_COUNT)
                    error stop 'energy second derivative'
                end if
            end do
        end do
    end do

    ! Leave a single displaced harmonic bond as the only internal coordinate.
    deallocate(geo%ihess_parts)
    top%solvent_id = 0
    top%nbonds = 1
    top%nangles = 0
    top%ndihedrals = 0
    top%nimpropers = 0
    top%nb_size = 0
    geo%crd = crd
    call ffdev_hessian_project_parts(top,geo)
    if( abs(geo%ihess_parts(1,HC_BOND)-top%bond_types(top%bonds(1)%bt)%k) > 1.0d-8 ) error stop 'single bond'
    if( any(geo%ihess_parts(1,HC_ANGLE:) /= 0) ) error stop 'inactive terms'

contains
! ==============================================================================
! check_corrections compares the redundant projection at the host geometry to
! Cartesian Jacobian differences. Also test a missing MM gradient using the
! host physical Hessian and gradient as a matching synthetic target.
! ==============================================================================

subroutine check_corrections()

    use ffdev_ihess_diagnostic

    implicit none
    type(GEOMETRY)          :: sample
    type(IHESS_STATS)       :: stats(2)
    real(DEVDP),parameter   :: h = 1.0d-5 ! Angstrom
    real(DEVDP),allocatable :: plus(:,:),minus(:,:),cart(:,:),coeff(:)
    real(DEVDP)             :: projected,reference
    integer                 :: row,component,atom,axis,output
    logical                 :: valid
    ! --------------------------------------------------------------------------

    ! Hold the minimum-norm internal gradient fixed for all Cartesian directions.
    allocate(plus(3*n,m),minus(3*n,m),cart(3*n,3*n))
    coeff = matmul(ijac,reshape(grd,[3*n]))
    do component=1,3*n
        atom = (component-1)/3+1
        axis = mod(component-1,3)+1
        crd(axis,atom) = geo%crd(axis,atom)+h
        call ffdev_jacobian_calc_all(top,crd,plus)
        crd(axis,atom) = geo%crd(axis,atom)-h
        call ffdev_jacobian_calc_all(top,crd,minus)
        crd(axis,atom) = geo%crd(axis,atom)
        cart(:,component) = matmul(plus-minus,coeff)/(2*h)
    end do
    do row=1,size(diag)
        reference = dot_product(ijac(row,:),matmul(cart,ijac(row,:)))
        call ffdev_ihess_diagnostic_diagonal(top,crd,ijac(row,:),coeff,1.0d-4,projected,valid)
        if( .not. valid ) error stop 'invalid redundant projection'
        if( abs(projected-reference) > 1.0d-6+1.0d-5*abs(reference) ) error stop 'redundant correction'
    end do

    ! Detach only the scratch pointer. Matching corrections should cancel.
    sample = geo
    sample%trg_crd => geo%crd
    sample%trg_hess => geo%hess
    sample%trg_grd => geo%grd
    sample%trg_ihess_angles => geo%ihess_angles
    sample%trg_crd_loaded = .true.
    sample%trg_hess_loaded = .true.
    sample%trg_grd_loaded = .true.
    nullify(sample%grd)
    output = DEV_OUT
    open(newunit=DEV_OUT,status='scratch')
    call ffdev_ihess_diagnostic_point(top,sample,.true.,.false.,'full',1.0d0,stats)
    close(DEV_OUT)
    DEV_OUT = output
    if( stats(1)%paired /= top%nangles .or. stats(1)%squares(3) > 1.0d-12 ) error stop 'scratch gradient'
    if( any(grd /= geo%grd) .or. any(hess /= geo%hess) .or. any(crd /= geo%crd) ) error stop 'diagnostic state'
    if( energy /= geo%total_ene .or. any(diag /= [geo%ihess_bonds,geo%ihess_angles]) ) error stop 'diagnostic cache'

end subroutine check_corrections


! ==============================================================================
! subroutine check_sensitivities
! Compare directional derivatives with independent force constant perturbations
! of the complete projected Hessian on the current redundant geometry.
! ==============================================================================

subroutine check_sensitivities()

    real(DEVDP),allocatable :: sensitivity(:,:),plus(:),minus(:)
    real(DEVDP),parameter   :: dk = 0.1d0
    real(DEVDP)             :: original
    integer                 :: col,row
    ! --------------------------------------------------------------------------

    ! Map one bond and one angle type to independent parameter columns.
    top%bond_types(1)%prm_k = 1
    top%angle_types(1)%prm_k = 2
    allocate(sensitivity(size(diag),2))
    call ffdev_hessian_ihess_pgrad(top,geo,ijac,[(row,row=1,size(diag))],sensitivity)
    if( any(geo%crd /= crd) ) error stop 'SIA changed coordinates'

    ! The Hessian is linear in each force constant at fixed geometry.
    do col=1,2
        if( col == 1 ) then
            original = top%bond_types(1)%k
            top%bond_types(1)%k = original + dk
        else
            original = top%angle_types(1)%k
            top%angle_types(1)%k = original + dk
        end if
        call ffdev_hessian_all(top,geo)
        call ffdev_hessian_calc_ihess(top,geo)
        plus = [geo%ihess_bonds,geo%ihess_angles]
        if( col == 1 ) top%bond_types(1)%k = original - dk
        if( col == 2 ) top%angle_types(1)%k = original - dk
        call ffdev_hessian_all(top,geo)
        call ffdev_hessian_calc_ihess(top,geo)
        minus = [geo%ihess_bonds,geo%ihess_angles]
        if( col == 1 ) top%bond_types(1)%k = original
        if( col == 2 ) top%angle_types(1)%k = original
        if( maxval(abs(sensitivity(:,col))) < 0.01d0 ) error stop 'empty sensitivity column'
        if( maxval(abs((plus-minus)/(2*dk)-sensitivity(:,col))) > 1.0d-7 ) error stop 'Hii sensitivity'
    end do
    top%bond_types(1)%prm_k = 0
    top%angle_types(1)%prm_k = 0
    call ffdev_hessian_all(top,geo)
    call ffdev_hessian_calc_ihess(top,geo)

end subroutine check_sensitivities

! ==============================================================================
! function energies
! ==============================================================================

function energies(u,v,x,y) result(e)

    integer     :: u,v
    real(DEVDP) :: x,y,e(HC_COUNT)
    ! --------------------------------------------------------------------------

    geo%crd = crd
    if( u > 0 ) geo%crd(mod(u-1,3)+1,(u-1)/3+1) = crd(mod(u-1,3)+1,(u-1)/3+1) + x
    if( v > 0 ) geo%crd(mod(v-1,3)+1,(v-1)/3+1) = crd(mod(v-1,3)+1,(v-1)/3+1) + y
    call ffdev_energy_all(top,geo)
    e = [geo%bond_ene,geo%angle_ene,geo%dih_ene,geo%impropr_ene,geo%ele14_ene,geo%rep14_ene,geo%dis14_ene, &
         geo%ele_ene,geo%rep_ene,geo%dis_ene,geo%solel_ene,geo%solnp_ene]

end function energies

end program ihess
