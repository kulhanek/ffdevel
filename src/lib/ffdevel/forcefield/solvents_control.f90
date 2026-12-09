! ==============================================================================
! This file is part of FFDevel.
!    Copyright (C) 2026 Petr Kulhanek, kulhanek@chemi.muni.cz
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

module ffdev_solvents_control

use ffdev_constants
use ffdev_variables

contains

! ==============================================================================
! subroutine ffdev_solvents_ctrl
! ==============================================================================

subroutine ffdev_solvents_ctrl(fin)

    use ffdev_solvents_dat
    use ffdev_utils
    use prmfile

    implicit none
    type(PRMFILE_TYPE)  :: fin
    ! --------------------------------------------
    character(MAX_PATH) :: solvent_type
    logical             :: retval
    integer             :: alloc_stat, i
    ! --------------------------------------------------------------------------

    write(DEV_OUT,*)
    call ffdev_utils_heading(DEV_OUT,'SOLVENTS', ':')

    ! this can be called only once
    if( NumOfSolvents .gt. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'{SOLVENTS} can be called only once!')
    end if

    ! count number of sections in the group
    NumOfSolvents = prmfile_count_group(fin)
    if( NumOfSolvents .le. 0 ) return

    ! allocate
    allocate(SolventList(NumOfSolvents), stat = alloc_stat)
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate memory for solvents!')
    end if

    retval = prmfile_first_section(fin)
    i = 1
    do while( retval )
        ! create solvent
        retval = prmfile_get_section_name(fin,solvent_type)

        write(DEV_OUT,*)
        write(DEV_OUT,10) trim(solvent_type)

        call ffdev_solvent_ctrl_create_solvent(SolventList(i)%Solvent,solvent_type)

        ! setup solvent
        call SolventList(i)%Solvent%init_solvene()
        call SolventList(i)%Solvent%load_solvene(fin)

        ! next
        retval = prmfile_next_section(fin)
        i = i + 1
    end do

10 format('# === [',A,'] ===')

end subroutine ffdev_solvents_ctrl

! ==============================================================================
! subroutine ffdev_solvent_ctrl_create_solvent
! ==============================================================================

subroutine ffdev_solvent_ctrl_create_solvent(mysolv,solvent_type)

    use ffdev_solvents_dat
    use ffdev_utils

    use ffdev_amber_gbsa

    implicit none
    class(SolventType),pointer  :: mysolv
    character(MAX_PATH)         :: solvent_type
    ! --------------------------------------------
    integer                     :: alloc_stat
    ! --------------------------------------------------------------------------

    select case(trim(solvent_type))
        case('amber-gbsa')
            allocate(AMBERGBSAType::mysolv, stat = alloc_stat)

    ! not found
        case default
            call ffdev_utils_exit(DEV_ERR,1, &
                       'The solvent '''//trim(solvent_type)//''' is not implemented!')
    end select

    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1, &
                   'Unable to allocate memory for the solvent : '''//trim(solvent_type)//'''!')
    end if

end subroutine ffdev_solvent_ctrl_create_solvent

! ------------------------------------------------------------------------------

end module ffdev_solvents_control
