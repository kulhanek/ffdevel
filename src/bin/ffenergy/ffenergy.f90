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

program ffdev_energy_program

    use ffdev_sizes
    use ffdev_utils
    use ffdev_constants
    use ffdev_variables
    use ffdev_topology
    use ffdev_geometry
    use ffdev_energy
    use ffdev_timers
    use ffdev_solvents_control
    use ffdev_solvents_dat
    use prmfile

    implicit none
    character(len=MAX_PATH) :: topname      ! input topology name
    character(len=MAX_PATH) :: crdname      ! input coordinate name
    character(len=MAX_PATH) :: arg
    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo
    logical                 :: write_pts
    logical                 :: read_solv
    character(len=MAX_PATH) :: solvents
    integer                 :: i
    type(PRMFILE_TYPE)      :: fin
    ! --------------------------------------------------------------------------

    call ffdev_utils_header('FF Energy')

    call ffdev_timers_init_top
    call ffdev_timers_init

    ! test number of input arguments
    if( command_argument_count() .lt. 2 ) then
        call print_usage()
        call ffdev_utils_exit(DEV_ERR,1,'Incorrect number of arguments was specified (at least two expected)!')
    end if

    call get_command_argument(1, topname)
    call get_command_argument(2, crdname)

    write_pts = .false.
    read_solv = .false.

    i = 3
    do while(  i .le. command_argument_count() ) 
        call get_command_argument(i, arg)
        i = i + 1
        select case(trim(arg))
            case('write')
                write_pts = .true.
            case('solvent')
                read_solv = .true.
                if( i .le. command_argument_count() ) then
                    call get_command_argument(i, solvents)
                end if
                i = i + 1
            case default
                call ffdev_utils_exit(DEV_ERR,1,'Unrecognized argument ('//trim(arg)//')')
        end select
    end do

    ! paths
    write(DEV_OUT,*)
    write(DEV_OUT,100) trim(topname)
    write(DEV_OUT,110) trim(crdname)

    ! load topology
    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'Simplified Topology','=')

    call ffdev_topology_init(top)
    call ffdev_topology_load(top,topname)
    call ffdev_topology_info(top)

    ! load coordinates
    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'Input Coordinates','=')

    call ffdev_geometry_init(geo)
    call ffdev_geometry_load_xyz(geo,crdname)
    call ffdev_geometry_info_input(geo)

    ! check coordinates and topology
    call ffdev_geometry_check_z(top,geo)

    if( read_solv ) then
        call prmfile_init(fin)

        if( .not. prmfile_read(fin,solvents) ) then
            call ffdev_utils_exit(DEV_ERR,1,'Specified solvent control file cannot be opened!')
        end if

        if( prmfile_open_group(fin,'SOLVENTS') ) then
            call ffdev_solvents_ctrl(fin)
        end if

        if( NumOfSolvents .gt. 1) then
            call ffdev_utils_exit(DEV_ERR,1,'Only one solvent can be specified in the solvent file!')
        end if

        if( NumOfSolvents .eq. 1 ) then
            top%solvent_id = 1
        end if
    end if

    ! finalize topology setup and calculate energy
    call ffdev_topology_finalize_setup(top)
    call ffdev_energy_all(top,geo)

    if( write_pts ) then
        write(DEV_OUT,*)
        call ffdev_utils_heading(DEV_OUT,'Writing final data','=')
        geo%title = 'calculated by ffenergy from '//trim(topname)//' and '//trim(crdname)
        call ffdev_geometry_info_input(geo)
        call ffdev_geometry_save_point(geo,crdname,.false.)
    end if

    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'FF Energies','=')
    call ffdev_geometry_info_ene(geo)

    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'FF AMBER Energies','=')
    call ffdev_geometry_info_ene_amber(geo)

    call ffdev_timers_finalize(.true.)

    call ffdev_utils_footer('FF Energy')

100 format('Simplified topology : ',A)
110 format('Input coordinates   : ',A)

contains

!===============================================================================
! subroutine:  print_usage
!===============================================================================

subroutine print_usage()

    implicit none
    ! --------------------------------------------------------------------------

    write(DEV_OUT,*)
    write(DEV_OUT,'(/,a,/)') '=== [usage] ===================================================================='
    write(DEV_OUT,10)
    write(DEV_OUT,*)

    return

10 format('    ffenergy <stopology> <point> [write] [solvent <file>]')

end subroutine print_usage

!===============================================================================

end program ffdev_energy_program
