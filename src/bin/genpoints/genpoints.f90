! ==============================================================================
! This file is part of FFDevel.
!    Copyright (C) 2026 Petr Kulhanek, kulhanek@chemi.muni.cz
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

program ffdev_genpoints_program

    use iso_fortran_env, only: int64
    use ffdev_sizes
    use ffdev_utils
    use ffdev_constants
    use ffdev_variables
    use ffdev_topology
    use ffdev_geometry
    use ffdev_restraints
    use prmfile
    use ffdev_genpoints_control
    use ffdev_genpoints_dat
    use ffdev_geoopt_control
    use ffdev_geoopt_dat, only: RstMode,RSTMODE_RESTRAINTS,RSTMODE_CONSTRAINTS
    use ffdev_solvents_dat
    use ffdev_solvents_control

    implicit none
    character(len=MAX_PATH) :: ctrlname      ! input control file name
    type(PRMFILE_TYPE)      :: fin
    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo
    type(GEOMETRY)          :: optgeo
    integer, allocatable    :: scan_indices(:)
    integer(int64)          :: base_count, sibling_count, failed_count, excluded_count
    integer                 :: idx
    ! --------------------------------------------------------------------------

    call ffdev_utils_header('Generate Points')

    ! check if control file was provided
    if( command_argument_count() .ne. 1 ) then
        call print_usage
        call ffdev_utils_exit(DEV_ERR,1,'No input file specified on the command line!')
    end if

    call get_command_argument(1, ctrlname)

    ! process control file -----------------------------------------------------
    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'Reading control file (I)', ':')
    write(DEV_OUT,'(a,a)') 'Control file name : ',trim(ctrlname)

    call prmfile_init(fin)

    if( .not. prmfile_read(fin,ctrlname) ) then
        call ffdev_utils_exit(DEV_ERR,1,'Specified control file cannot be opened!')
    end if

    if( .not. prmfile_open_group(fin,'MAIN') ) then
        call ffdev_utils_exit(DEV_ERR,1,'Specified control file does not contain {MAIN} group!')
    end if

    call ffdev_genpoints_ctrl_files(fin)

    ! --------------------------------------------------------------------------
    ! now we need to load files as they are used in some control sections
    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'Input data', ':')

    ! load topology
    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'Simplified Topology','=')

    call ffdev_topology_init(top)
    call ffdev_topology_load(top,GenTopName)
    call ffdev_topology_info(top)

    ! load coordinates
    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'XYZ Coordinates','=')

    call ffdev_geometry_init(geo)
    call ffdev_geometry_load_point(geo,GenCrdName)
    call ffdev_geometry_info_input(geo)
    write(DEV_OUT,*)
    call ffdev_geometry_info_point_header(GEO_INFO_NOENERGY)
    call ffdev_geometry_info_point(geo,GEO_INFO_NOENERGY)

    ! check coordinates and topology
    if( top%natoms .ne. geo%natoms ) then
        call ffdev_utils_exit(DEV_ERR,1,'Topology and coordinates are not compatible (different number of atoms)!')
    end if

    ! finalize topology and geometry setup
    call ffdev_topology_finalize_setup(top)
! --------------------------------------------------------------------------

    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'Reading control file (II)', ':')
    write(DEV_OUT,'(a,a)') 'Control file name : ',trim(ctrlname)

    ! read the rest of the control files
    call ffdev_genpoints_ctrl_points(fin)
    call ffdev_genpoints_read_restraints(fin,geo)

    call ffdev_geoopt_ctrl_minimize(fin)

    ! try to load solvent
    if( prmfile_open_group(fin,'SOLVENTS') ) then
        call ffdev_solvents_ctrl(fin)
    end if

    if( NumOfSolvents .gt. 1) then
        call ffdev_utils_exit(DEV_ERR,1,'Only one solvent can be specified in the control file!')
    end if

    if( NumOfSolvents .eq. 1 ) then
        top%solvent_id = 1
    end if

    ! check if everything was read
    if( prmfile_count_ulines(fin) .ne. 0 ) then
        write(DEV_OUT,*)
        call prmfile_dump(fin,DEV_OUT,.true.)
        call ffdev_utils_exit(DEV_ERR,1,'Unprocessed lines found in the control file!')
    end if

    ! release the file
    call prmfile_clear(fin)

    ! --------------------------------------------------------------------------
    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'Generate points', ':')

    select case(GeneratorMethod)
        case(GENPOINTS_SYSTEMATIC_METHOD)
            call genpoints_systematic
        case(GENPOINTS_SOBOL_METHOD)
            call genpoints_sobol
    end select

    ! --------------------------------------------------------------------------

    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'Optimize points', ':')
    scan_indices = pack([(idx,idx=1,size(InputRestraints))],[(InputRestraints(idx)%scan,idx=1,size(InputRestraints))])
    call genpoints_optimize_points(optgeo,scan_indices)

    ! --------------------------------------------------------------------------

    failed_count = count(.not. Points%optimized,kind=int64)
    excluded_count = 0
    sibling_count = 0
    if( PerturbSiblings ) then
        write(DEV_OUT,*)
        call ffdev_utils_heading(DEV_OUT,'Perturb sibling torsions', ':')

        call genpoints_perturb_siblings(scan_indices,sibling_count)
    end if

    ! --------------------------------------------------------------------------
    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'Finalize', ':')
    call genpoints_save_points(optgeo)

    write(DEV_OUT,'(a,i0)') 'Number of base points               = ',base_count
    write(DEV_OUT,'(a,i0)') 'Number of sibling perturbations     = ',sibling_count
    write(DEV_OUT,'(a,i0)') 'Number of generated points          = ',base_count + sibling_count
    write(DEV_OUT,'(a,i0)') 'Number of failed optimizations      = ',failed_count
    write(DEV_OUT,'(a,i0)') 'Number of points above maxenergy    = ',excluded_count

    deallocate(Points,InputRestraints)
    call ffdev_geometry_destroy(optgeo)
    call ffdev_geometry_destroy(geo)
    call ffdev_topology_destroy(top)

    call ffdev_utils_footer('Generate Points')

contains

!===============================================================================
! subroutine print_usage
!===============================================================================

subroutine print_usage()

    implicit none
    ! --------------------------------------------------------------------------

    write(DEV_OUT,*)
    write(DEV_OUT,'(/,a,/)') '=== [usage] ===================================================================='
    write(DEV_OUT,'(a,/)') '    genpoints <ctrlinput>'

end subroutine print_usage

!===============================================================================
! subroutine genpoints_systematic
!===============================================================================

subroutine genpoints_systematic

    implicit none
    integer         :: nscan, i, j, grid_index
    real(DEVDP)     :: start, step, angle
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(A)') 'Method = systematic'

    nscan = count(InputRestraints%scan)
    NPoints = 1
    do j=1,nscan
        if( NPoints > huge(NPoints) / NumOf1DPoints ) then
            call ffdev_utils_exit(DEV_ERR,1,'Too many points for the systematic scan!')
        end if
        NPoints = NPoints * NumOf1DPoints
    end do
    write(DEV_OUT,'(a,i0)') 'Number of scanned CVs = ',nscan
    write(DEV_OUT,'(a,i0)') 'Number of grid points = ',NPoints

    call genpoints_init_points(nscan)
    start = StartValue * DEV_D2R
    step = 2.0_DEVDP * DEV_PI / NumOf1DPoints
    do i=1,NPoints
        ! Enumerate with the first scanned restraint varying fastest.
        grid_index = i - 1
        do j=1,nscan
            angle = start + step * mod(grid_index,NumOf1DPoints)
            Points(i)%dihedrals(j) = modulo(angle+DEV_PI,2*DEV_PI) - DEV_PI
            grid_index = grid_index / NumOf1DPoints
        end do
    end do

end subroutine genpoints_systematic

!===============================================================================
! subroutine genpoints_sobol
!===============================================================================

subroutine genpoints_sobol

    use ffdev_genpoints_maths, only: sobol_sequence

    implicit none
    integer                     :: nscan, i
    real(DEVDP), allocatable    :: samples(:,:)
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(A)') 'Method = sobol'

    nscan = count(InputRestraints%scan)
    call sobol_sequence(nscan,NumOfBits,Scramble,samples)
    NPoints = size(samples,2)
    write(DEV_OUT,'(a,i0)') 'Number of scanned CVs = ',nscan
    write(DEV_OUT,'(a,i0)') 'Number of Sobol points = ',NPoints

    call genpoints_init_points(nscan)
    do i=1,NPoints
        Points(i)%dihedrals(:) = DEV_PI * (2.0_DEVDP * samples(:,i) - 1.0_DEVDP)
    end do

end subroutine genpoints_sobol

!===============================================================================

subroutine genpoints_init_points(nscan)

    implicit none
    integer, intent(in) :: nscan
    integer             :: i, alloc_status
    ! --------------------------------------------------------------------------

    allocate(Points(NPoints),stat=alloc_status)
    if( alloc_status /= 0 ) call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate points!')

    do i=1,NPoints
        allocate(Points(i)%dihedrals(nscan),stat=alloc_status)
        if( alloc_status /= 0 ) call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate point data!')
        Points(i)%energy = 0.0_DEVDP
        Points(i)%optimized = .false.
    end do

end subroutine genpoints_init_points

!===============================================================================

subroutine genpoints_init_optgeo(tmpgeo,extra)

    use ffdev_gradient_utils

    implicit none
    type(GEOMETRY), intent(out) :: tmpgeo
    integer, intent(in) :: extra
    integer :: j

    call ffdev_geometry_allocate(tmpgeo,top%natoms)
    call ffdev_gradient_allocate(tmpgeo)
    tmpgeo%nrst = size(InputRestraints) + extra
    allocate(tmpgeo%rst(tmpgeo%nrst))
    do j=1,size(InputRestraints)
        associate(rst => tmpgeo%rst(j), inp => InputRestraints(j))
            rst%cvtype = inp%cvtype
            allocate(rst%ai(size(inp%ai)),source=inp%ai)
        end associate
    end do

    do j=size(InputRestraints)+1,tmpgeo%nrst
        tmpgeo%rst(j)%cvtype = 'D'
        allocate(tmpgeo%rst(j)%ai(4))
    end do
    allocate(tmpgeo%z(top%natoms))
    do j=1,top%natoms
        tmpgeo%z(j) = top%atom_types(top%atoms(j)%typeid)%z
    end do

end subroutine genpoints_init_optgeo

!===============================================================================

subroutine genpoints_set_restraints(tmpgeo,i,scanned)

    implicit none
    type(GEOMETRY), intent(inout) :: tmpgeo
    integer, intent(in) :: i, scanned(:)
    integer :: j, k

    ! Driving can modify targets, so restore all input restraints on every run.
    do j=1,size(InputRestraints)
        tmpgeo%rst(j)%trg_value = InputRestraints(j)%trg_value
    end do
    do k=1,size(scanned)
        tmpgeo%rst(scanned(k))%trg_value = Points(i)%dihedrals(k)
    end do

end subroutine genpoints_set_restraints

!===============================================================================
! subroutine genpoints_optimize_points
!===============================================================================

subroutine genpoints_optimize_points(tmpgeo,scanned)

    use ffdev_geoopt

    implicit none
    type(GEOMETRY), intent(out) :: tmpgeo
    integer, intent(in) :: scanned(:)
    integer         :: i, step, source
    integer, allocatable :: nearest(:)
    logical, allocatable :: pending(:)
    real(DEVDP), allocatable :: distance(:)
    ! --------------------------------------------------------------------------

    call genpoints_init_optgeo(tmpgeo,0)
    allocate(distance(NPoints),nearest(NPoints),pending(NPoints))
    pending = .true.
    distance = huge(1.0_DEVDP)
    MinOptEnergyPtsIndex = 0
    MinOptEnergy = huge(1.0_DEVDP)
    tmpgeo%crd = geo%crd
    call update_nearest_points(tmpgeo,scanned,0,pending,distance,nearest)

    do step=1,NPoints
        i = minloc(distance,dim=1,mask=pending)
        pending(i) = .false.
        source = nearest(i)
        write(DEV_OUT,'(/,a)') '# ==============================================================================' 
        if( source == 0 ) then
            tmpgeo%crd = geo%crd
            write(DEV_OUT,'(a,i0,a)') '# Optimizing point ',i,' from input geometry'
        else
            tmpgeo%crd = Points(source)%crd
            write(DEV_OUT,'(a,i0,a,i0)') '# Optimizing point ',i,' from point ',source
        end if
        write(DEV_OUT,'(a)') '# ==============================================================================' 

        call genpoints_set_restraints(tmpgeo,i,scanned)
        if( RstMode == RSTMODE_RESTRAINTS ) call ffdev_restraints_get_values(tmpgeo)
        call ffdev_geoopt_run(DEV_OUT,top,tmpgeo)
        if( tmpgeo%trg_crd_optfailed ) then
            write(DEV_OUT,'(a,i0)') 'Skipping failed optimization of point ',i
            cycle
        end if

        ! Only converged points need a coordinate array.
        Points(i)%crd = tmpgeo%crd
        Points(i)%energy = tmpgeo%total_ene
        Points(i)%optimized = .true.
        ! Discard distances to the input once an optimized geometry is available.
        if( MinOptEnergyPtsIndex == 0 ) distance = huge(1.0_DEVDP)
        if( Points(i)%energy < MinOptEnergy ) then
            MinOptEnergy = Points(i)%energy
            MinOptEnergyPtsIndex = i
        end if
        call update_nearest_points(tmpgeo,scanned,i,pending,distance,nearest)
    end do

    if( MinOptEnergyPtsIndex == 0 ) call ffdev_utils_exit(DEV_ERR,1,'No point optimization converged!')
    write(DEV_OUT,'(/,a,f16.7,a,i0)') 'Minimum energy after optimization = ',MinOptEnergy,' found for point ',MinOptEnergyPtsIndex

end subroutine genpoints_optimize_points

!===============================================================================

subroutine update_nearest_points(ref,scanned,source,pending,distance,nearest)

    implicit none
    type(GEOMETRY), intent(in) :: ref
    integer, intent(in) :: scanned(:), source
    logical, intent(in) :: pending(:)
    real(DEVDP), intent(inout) :: distance(:)
    integer, intent(inout) :: nearest(:)
    real(DEVDP) :: angles(size(scanned)), d2
    integer :: i, k
    ! --------------------------------------------------------------------------

    do k=1,size(scanned)
        angles(k) = ffdev_restraints_cv_value(ref%crd,ref%rst(scanned(k)))
    end do

    ! Only the newly optimized geometry can improve a pending point's best distance.
    do i=1,NPoints
        if( .not. pending(i) ) cycle
        d2 = 0.0_DEVDP
        do k=1,size(scanned)
            d2 = d2 + ffdev_geometry_get_dihedral_deviation(Points(i)%dihedrals(k),angles(k))**2
        end do
        if( d2 < distance(i) ) then
            distance(i) = d2
            nearest(i) = source
        end if
    end do

end subroutine update_nearest_points

!===============================================================================

function genpoints_filename(order) result(filename)

    implicit none
    integer, intent(in) :: order
    character(len=MAX_PATH) :: filename
    character(len=32) :: suffix
    integer :: n

    n = len_trim(GenOutName)
    if( n >= 4 ) then
        if( GenOutName(n-3:n) == '.pts' ) n = n - 4
    end if
    select case(order)
        case(0)
            suffix = '-base.pts'
        case(1)
            suffix = '-singlepert.pts'
        case(2)
            suffix = '-doublepert.pts'
        case(3)
            suffix = '-triplepert.pts'
        case default
            write(suffix,'(a,i0,a)') '-',order,'pert.pts'
    end select
    if( n + len_trim(suffix) > len(filename) ) call ffdev_utils_exit(DEV_ERR,1,'Point file name too long!')
    filename = GenOutName(:n)//trim(suffix)

end function genpoints_filename

!===============================================================================

function torsion_atoms(idx) result(atoms)

    implicit none
    integer, intent(in) :: idx
    integer :: atoms(4)

    associate(d => top%dihedrals(idx))
        atoms = [d%ai,d%aj,d%ak,d%al]
    end associate

end function torsion_atoms

!===============================================================================

subroutine genpoints_detect_siblings(scanned,groups,ng)

    implicit none
    integer, intent(in) :: scanned(:)
    type(GENSIBLINGGROUP), intent(out) :: groups(:)
    integer, intent(out) :: ng
    integer :: i, j, k, bond(2), atoms(4), n
    integer, allocatable :: candidates(:)

    allocate(candidates(top%ndihedrals))
    ng = 0
    scans: do i=1,size(scanned)
        bond = InputRestraints(scanned(i))%ai(2:3)
        if( bond(1) > bond(2) ) bond = bond(2:1:-1)
        do j=1,ng
            if( all(groups(j)%bond == bond) ) cycle scans
        end do

        n = 0
        torsions: do j=1,top%ndihedrals
            atoms = torsion_atoms(j)
            if( atoms(2) > atoms(3) ) atoms = atoms(4:1:-1)
            if( any(atoms(2:3) /= bond) ) cycle
            do k=1,size(InputRestraints)
                if( InputRestraints(k)%cvtype /= 'D' ) cycle
                associate(ai => InputRestraints(k)%ai)
                    if( all(ai == atoms) .or. all(ai == atoms(4:1:-1)) ) cycle torsions
                end associate
            end do
            do k=1,n
                if( all(torsion_atoms(candidates(k)) == atoms) .or. &
                    all(torsion_atoms(candidates(k)) == atoms(4:1:-1)) ) cycle torsions
            end do
            n = n + 1
            candidates(n) = j
        end do torsions
        write(DEV_OUT,'(a,2i6,a,i0)') 'Central bond ',bond,'  siblings = ',n
        if( n == 0 ) cycle
        ng = ng + 1
        groups(ng)%bond = bond
        groups(ng)%dihedrals = candidates(:n)
        do j=1,n
            write(DEV_OUT,'(a,4i6)') '    D ',torsion_atoms(candidates(j))
        end do
    end do scans

end subroutine genpoints_detect_siblings

!===============================================================================

subroutine genpoints_select_siblings(groups,selected)

    implicit none
    type(GENSIBLINGGROUP), intent(in) :: groups(:)
    integer, intent(out) :: selected(:)
    integer :: pool(size(groups)), j, k, g
    real(DEVDP) :: rnd(2)

    ! Draw groups without replacement, then one torsion per group.
    pool = [(j,j=1,size(groups))]
    do j=1,size(selected)
        call random_number(rnd)
        k = j + int(rnd(1)*(size(groups)-j+1))
        g = pool(k)
        pool(k) = pool(j)
        k = 1 + int(rnd(2)*size(groups(g)%dihedrals))
        selected(j) = groups(g)%dihedrals(k)
    end do

end subroutine genpoints_select_siblings

!===============================================================================
! function above_energy_limit
!
! Return true if the optimized energy exceeds the allowed increase over
! the minimum of the converged base points. A negative limit disables filtering.
!===============================================================================

logical function above_energy_limit(energy)

    implicit none
    real(DEVDP),intent(in) :: energy
    ! --------------------------------------------------------------------------

    above_energy_limit = MaxEnergy >= 0.0_DEVDP .and. energy - MinOptEnergy > MaxEnergy

end function above_energy_limit

!===============================================================================
! subroutine genpoints_perturb_point
!
! Optimize all sign combinations of selected sibling torsions for base point i.
! tmpgeo holds the working geometry and scanned lists the scan restraints.
! converged counts successes for this order and saved counts written siblings.
!===============================================================================

subroutine genpoints_perturb_point(tmpgeo,i,scanned,selected,converged,saved)

    use ffdev_geoopt

    implicit none
    type(GEOMETRY), intent(inout) :: tmpgeo
    integer, intent(in) :: i, scanned(:), selected(:)
    integer(int64), intent(inout) :: converged, saved
    ! -------------------------------------------
    integer(int64) :: mask
    integer :: j, order
    real(DEVDP) :: angle(size(selected)), delta(size(selected)), target
    character(len=size(selected)) :: signs

    ! --------------------------------------------------------------------------

    order = size(selected)
    call random_number(delta)
    delta = abs(BasePerturbation + RandomPerturbation*delta)*DEV_D2R
    do j=1,order
        associate(rst => tmpgeo%rst(size(InputRestraints)+j))
            rst%ai = torsion_atoms(selected(j))
            angle(j) = ffdev_restraints_cv_value(Points(i)%crd,rst)
        end associate
    end do

    do mask=0_int64,2_int64**order-1
        tmpgeo%crd = Points(i)%crd
        call genpoints_set_restraints(tmpgeo,i,scanned)
        do j=1,order
            signs(j:j) = merge('-','+',btest(mask,j-1))
            target = angle(j) + merge(-delta(j),delta(j),btest(mask,j-1))
            tmpgeo%rst(size(InputRestraints)+j)%trg_value = modulo(target+DEV_PI,2*DEV_PI) - DEV_PI
        end do
        write(tmpgeo%title,'(a,i0,a,i0,a,a)') 'Point ',i,' perturbation ',order,' signs ',signs
        write(DEV_OUT,'(/,a)') trim(tmpgeo%title)
        if( RstMode == RSTMODE_RESTRAINTS ) call ffdev_restraints_get_values(tmpgeo)
        call ffdev_geoopt_run(DEV_OUT,top,tmpgeo)
        if( tmpgeo%trg_crd_optfailed ) then
            write(DEV_OUT,'(a)') 'Skipping failed perturbation.'
            cycle
        end if
        converged = converged + 1

        ! Test each sibling independently, even if its parent exceeds the limit.
        if( above_energy_limit(tmpgeo%total_ene) ) then
            excluded_count = excluded_count + 1
            cycle
        end if
        call ffdev_restraints_get_values(tmpgeo)
        call ffdev_geometry_write_optpts(tmpgeo,DEV_TRAJ)
        saved = saved + 1
    end do

end subroutine genpoints_perturb_point

!===============================================================================
! subroutine genpoints_perturb_siblings
!
! Generate sibling perturbations for optimized base points.
!
! scanned - indices of scanned restraints
! saved   - number of sibling points written across all perturbation orders
!===============================================================================

subroutine genpoints_perturb_siblings(scanned,saved)

    implicit none
    integer,intent(in)         :: scanned(:)
    integer(int64),intent(out) :: saved
    ! -------------------------------------------
    type(GENSIBLINGGROUP) :: groups(size(scanned))
    type(GEOMETRY) :: tmpgeo
    integer, allocatable :: selected(:)
    integer :: i, order, ng
    integer(int64) :: attempts, total, converged
    character(len=MAX_PATH) :: filename

    ! --------------------------------------------------------------------------
    saved = 0
    call genpoints_detect_siblings(scanned,groups,ng)
    if( ng == 0 ) then
        write(DEV_OUT,'(a)') 'WARNING: No eligible sibling torsions.'
        return
    end if
    if( abs(BasePerturbation)+abs(RandomPerturbation) <= 0.0_DEVDP ) then
        write(DEV_OUT,'(a)') 'WARNING: Zero perturbations generate redundant geometries.'
    end if

    total = 0
    attempts = count(Points%optimized,kind=int64)
    do order=1,ng
        if( attempts > (huge(total)-total)/2 ) call ffdev_utils_exit(DEV_ERR,1,'Too many sibling perturbations!')
        attempts = 2*attempts
        total = total + attempts
    end do
    write(DEV_OUT,'(a,i0)') 'Planned sibling optimizations = ',total

    do order=1,ng
        filename = genpoints_filename(order)
        write(DEV_OUT,'(a,a)') 'Perturbed points file = ',trim(filename)
        call ffdev_utils_open(DEV_TRAJ,filename,'R')
        call genpoints_init_optgeo(tmpgeo,order)
        allocate(selected(order))
        converged = 0
        do i=1,NPoints
            if( .not. Points(i)%optimized ) cycle
            call genpoints_select_siblings(groups(:ng),selected)
            call genpoints_perturb_point(tmpgeo,i,scanned,selected,converged,saved)
        end do
        close(DEV_TRAJ)
        deallocate(selected)
        call ffdev_geometry_destroy(tmpgeo)
        attempts = count(Points%optimized,kind=int64)*2_int64**order
        failed_count = failed_count + attempts - converged
        write(DEV_OUT,'(a,i0,a,i0,a,i0,a,i0)') 'Order ',order,' attempted = ',attempts, &
                                              ' converged = ',converged,' failed = ',attempts-converged
    end do

end subroutine genpoints_perturb_siblings

!===============================================================================
! subroutine genpoints_save_points
!
! Use working geometry optgeo to write retained base points, their energy
! profile and the minimum geometry. Count written and excluded base points.
!===============================================================================

subroutine genpoints_save_points(optgeo)

    implicit none
    type(GEOMETRY) :: optgeo
    character(len=MAX_PATH) :: filename
    integer        :: i, j, write_stat
    real(DEVDP)    :: values(optgeo%nrst)
    ! --------------------------------------------------------------------------

    filename = GenOutName
    if( PerturbSiblings ) filename = genpoints_filename(0)
    write(DEV_OUT,'(a,a)') 'File name with generated points     = ',trim(filename)
    write(DEV_OUT,'(a,a)') 'File name with global minimum point = ',trim(GenFinName)

    write(DEV_OUT,'(a,a)') 'File name with energy profile       = ',trim(GenENEName)

    base_count = 0
    call ffdev_utils_open(DEV_TRAJ,filename,'U')
    call ffdev_utils_open(DEV_OTRAJ,GenENEName,'R')
    do i=1,NPoints
        if( .not. Points(i)%optimized ) cycle
        if( above_energy_limit(Points(i)%energy) ) then
            excluded_count = excluded_count + 1
            cycle
        end if
        base_count = base_count + 1
        write(optgeo%title,'(a,i0)') 'Point ',i
        optgeo%crd = Points(i)%crd
        optgeo%total_ene = Points(i)%energy
        ! The last attempted point may have failed or used different targets.
        optgeo%exact_constraints = RstMode == RSTMODE_CONSTRAINTS .and. optgeo%nrst > 0
        if( optgeo%exact_constraints ) call genpoints_set_restraints(optgeo,i,scan_indices)
        call ffdev_restraints_get_values(optgeo)
        call ffdev_geometry_write_optpts(optgeo,DEV_TRAJ)
        if( i == MinOptEnergyPtsIndex ) call ffdev_geometry_save_optpts(optgeo,GenFinName)

        ! Report measured CVs in the same units and order as the PTS restraints.
        do j=1,optgeo%nrst
            values(j) = optgeo%rst(j)%value
            if( optgeo%rst(j)%cvtype /= 'B' ) values(j) = values(j) * DEV_R2D
        end do
        write(DEV_OTRAJ,'(*(F20.6,1X))',iostat=write_stat) optgeo%total_ene - MinOptEnergy, values
        if( write_stat /= 0 ) call ffdev_utils_exit(DEV_ERR,1,'Unable to write energy profile!')
    end do
    close(DEV_OTRAJ)
    close(DEV_TRAJ)

end subroutine genpoints_save_points

!===============================================================================

end program ffdev_genpoints_program
