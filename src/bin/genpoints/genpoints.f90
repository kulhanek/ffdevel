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

    implicit none
    character(len=MAX_PATH) :: ctrlname      ! input control file name
    type(PRMFILE_TYPE)      :: fin
    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo
    type(GEOMETRY)          :: optgeo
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
    call ffdev_utils_heading(DEV_OUT,'Reading control file', ':')
    write(DEV_OUT,'(a,a)') 'Control file name : ',trim(ctrlname)

    call prmfile_init(fin)

    if( .not. prmfile_read(fin,ctrlname) ) then
        call ffdev_utils_exit(DEV_ERR,1,'Specified control file cannot be opened!')
    end if

    if( .not. prmfile_open_group(fin,'MAIN') ) then
        call ffdev_utils_exit(DEV_ERR,1,'Specified control file does not contain {MAIN} group!')
    end if

    call ffdev_genpoints_ctrl_files(fin)
    call ffdev_genpoints_ctrl_points(fin)
    call ffdev_genpoints_read_restraints(fin)

    call ffdev_geoopt_ctrl_minimize(fin)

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
    call ffdev_utils_heading(DEV_OUT,'Generate points', ':')

    select case(GeneratorMethod)
        case(GENPOINTS_SYSTEMATIC_METHOD)
            call genpoints_systematic
        case(GENPOINTS_SOBOL_METHOD)
            call genpoints_sobol
    end select

    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'Optimize points', ':')
    call genpoints_optimize_points(optgeo)

    ! --------------------------------------------------------------------------
    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'Finalize', ':')
    call genpoints_save_points(optgeo)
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
    real(DEVDP)     :: step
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
    step = 2.0_DEVDP * DEV_PI / NumOf1DPoints
    do i=1,NPoints
        ! Enumerate [-pi,pi) with the first scanned restraint varying fastest.
        grid_index = i - 1
        do j=1,nscan
            Points(i)%dihedrals(j) = -DEV_PI + step * mod(grid_index,NumOf1DPoints)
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
! subroutine genpoints_optimize_points
!===============================================================================

subroutine genpoints_optimize_points(tmpgeo)

    use ffdev_gradient_utils
    use ffdev_geoopt

    implicit none
    type(GEOMETRY), intent(out) :: tmpgeo
    integer         :: i, j, k, step, source
    integer, allocatable :: scanned(:), nearest(:)
    logical, allocatable :: pending(:)
    real(DEVDP), allocatable :: distance(:)
    ! --------------------------------------------------------------------------

    call ffdev_geometry_allocate(tmpgeo,top%natoms)
    call ffdev_gradient_allocate(tmpgeo)
    tmpgeo%nrst = size(InputRestraints)
    allocate(tmpgeo%rst(tmpgeo%nrst))
    scanned = pack([(j,j=1,tmpgeo%nrst)],InputRestraints%scan)
    do j=1,tmpgeo%nrst
        associate(rst => tmpgeo%rst(j), inp => InputRestraints(j))
            if( any(inp%ai > top%natoms) ) call ffdev_utils_exit(DEV_ERR,1,'Restraint atom index out of range!')
            rst%cvtype = inp%cvtype
            allocate(rst%ai(size(inp%ai)),source=inp%ai)
        end associate
    end do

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

        ! Driving can modify targets, so restore all fixed restraints on every run.
        do j=1,tmpgeo%nrst
            tmpgeo%rst(j)%trg_value = InputRestraints(j)%trg_value
            if( tmpgeo%rst(j)%cvtype /= 'B' ) tmpgeo%rst(j)%trg_value = tmpgeo%rst(j)%trg_value * DEV_D2R
        end do
        do k=1,size(scanned)
            tmpgeo%rst(scanned(k))%trg_value = Points(i)%dihedrals(k)
        end do
        call ffdev_restraints_get_values(tmpgeo)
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

subroutine genpoints_save_points(optgeo)

    implicit none
    type(GEOMETRY) :: optgeo
    integer        :: i, j, write_stat
    real(DEVDP)    :: values(optgeo%nrst)
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(a,a)') 'File name with generated points     = ',trim(GenOutName)
    write(DEV_OUT,'(a,i0)') 'Number of generated points          = ',count(Points%optimized)
    write(DEV_OUT,'(a,a)') 'File name with global minimum point = ',trim(GenFinName)

    write(DEV_OUT,'(a,a)') 'File name with energy profile       = ',trim(GenENEName)

    allocate(optgeo%z(top%natoms))
    do i=1,top%natoms
        optgeo%z(i) = top%atom_types(top%atoms(i)%typeid)%z
    end do

    call ffdev_utils_open(DEV_TRAJ,GenOutName,'U')
    call ffdev_utils_open(DEV_OTRAJ,GenENEName,'R')
    do i=1,NPoints
        if( .not. Points(i)%optimized ) cycle
        write(optgeo%title,'(a,i0)') 'Point ',i
        optgeo%crd = Points(i)%crd
        optgeo%total_ene = Points(i)%energy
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
