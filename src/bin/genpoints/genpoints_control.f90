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

module ffdev_genpoints_control

use ffdev_sizes, only:          DEVDP
use ffdev_constants, only:      CND_GT
use ffdev_control_utils, only:  ffdev_ctrl_open_section, ffdev_ctrl_read_stritem, ffdev_ctrl_read_keyitem, &
                                ffdev_ctrl_read_logical, ffdev_ctrl_read_real8, ffdev_ctrl_read_integer, &
                                ffdev_ctrl_check_integer
use ffdev_variables, only:      DEV_OUT, DEV_ERR

implicit none
contains

!===============================================================================
! subroutine ffdev_genpoints_ctrl_files
!===============================================================================

subroutine ffdev_genpoints_ctrl_files(fin)

    use prmfile
    use ffdev_genpoints_dat
    use ffdev_utils

    implicit none
    type(PRMFILE_TYPE)  :: fin
    ! -------------------------------------------
    logical             :: found
    ! --------------------------------------------------------------------------

    call ffdev_ctrl_open_section(fin,'files',found)
    if( .not. found ) then
        call ffdev_utils_exit(DEV_ERR,1,'[files] section not found.')
    end if

    GenTopName = ''
    call ffdev_ctrl_read_stritem(fin,'Topology file (topology)',GenTopName)
    if( len_trim(GenTopName) .eq. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Topology (topology) is not specified!')
    end if

    GenCrdName = ''
    call ffdev_ctrl_read_stritem(fin,'Initial coordinate file (input)',GenCrdName)
    if( len_trim(GenCrdName) .eq. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Input coordinates (input) are required!')
    end if

    call ffdev_ctrl_read_stritem(fin,'Output points (output)',GenOutName)
    call ffdev_ctrl_read_stritem(fin,'Energy profile (energy)',GenENEName)
    call ffdev_ctrl_read_stritem(fin,'Global point (global)',GenFinName)

end subroutine ffdev_genpoints_ctrl_files

!===============================================================================
! subroutine ffdev_genpoints_ctrl_points
!===============================================================================

subroutine ffdev_genpoints_ctrl_points(fin)

    use ffdev_genpoints_dat
    use prmfile
    use ffdev_utils

    implicit none
    type(PRMFILE_TYPE)  :: fin
    ! --------------------------------------------
    logical             :: found
    ! --------------------------------------------------------------------------

    call ffdev_ctrl_open_section(fin,'points',found)
    call ffdev_ctrl_read_keyitem(fin,'Point generator method (method)',GENPOINTS_NAMES,GeneratorMethod)
    call ffdev_ctrl_read_logical(fin,'Perturb sibling torsions (siblings)',PerturbSiblings)
    call ffdev_ctrl_read_real8(fin,'Base perturbation (basepert)',BasePerturbation,'F16.1')
    call ffdev_ctrl_read_real8(fin,'Random perturbation (rndpert)',RandomPerturbation,'F16.1')
    call ffdev_ctrl_read_real8(fin,'Maximum energy above base minimum (maxene)',MaxEnergy,'F16.1')
    if( .not. found ) return

    select case(GeneratorMethod)
        case(GENPOINTS_SYSTEMATIC_METHOD)
            call read_systematic_method(fin)
        case(GENPOINTS_SOBOL_METHOD)
            call read_sobol_method(fin)
        case default
            call ffdev_utils_exit(DEV_ERR,1,'Unknown generator method!')
    end select

end subroutine ffdev_genpoints_ctrl_points

!===============================================================================
! subroutine read_systematic_method
!===============================================================================

subroutine read_systematic_method(fin)

    use prmfile
    use ffdev_genpoints_dat

    implicit none
    type(PRMFILE_TYPE)  :: fin
    ! --------------------------------------------------------------------------

    call ffdev_ctrl_open_section(fin,'systematic')
    call ffdev_ctrl_read_integer(fin,'Number of CV steps (nsteps)',NumOf1DPoints,'I12')
    call ffdev_ctrl_check_integer('systematic','nsteps',NumOf1DPoints,1,CND_GT)
    call ffdev_ctrl_read_real8(fin,'Start value (start)',StartValue,'F16.1')

end subroutine read_systematic_method

!===============================================================================
! subroutine read_sobol_method
!===============================================================================

subroutine read_sobol_method(fin)

    use prmfile
    use ffdev_genpoints_dat

    implicit none
    type(PRMFILE_TYPE)  :: fin
    ! --------------------------------------------------------------------------

    call ffdev_ctrl_open_section(fin,'sobol')
    call ffdev_ctrl_read_integer(fin,'Number of bits (nbits)',NumOfBits,'I12')
    call ffdev_ctrl_check_integer('sobol','nbits',NumOfBits,1,CND_GT)
    call ffdev_ctrl_read_logical(fin,'Scramble sequence (scramble)',Scramble)

end subroutine read_sobol_method

!===============================================================================
! subroutine ffdev_genpoints_read_restraints
!===============================================================================

subroutine ffdev_genpoints_read_restraints(fin,geo)

    use ffdev_constants, only: DEV_D2R
    use ffdev_geometry_dat, only: GEOMETRY, RESTRAINT
    use ffdev_restraints, only: ffdev_restraints_cv_value
    use prmfile
    use ffdev_genpoints_dat
    use ffdev_utils

    implicit none
    type(PRMFILE_TYPE)  :: fin
    type(GEOMETRY), intent(in) :: geo
    type(RESTRAINT)     :: cv
    integer, target     :: atoms(4)
    logical             :: keep, found
    integer             :: i, j, natoms, ios, nrestraints
    character(256)      :: field
    ! --------------------------------------------------------------------------

    call ffdev_ctrl_open_section(fin,'restraints',found)
    if( .not. found ) then
        call ffdev_utils_exit(DEV_ERR,1,'[restraints] section not found.')
    end if

    nrestraints = 0
    do while( prmfile_get_line(fin,field) )
        nrestraints = nrestraints + 1
    end do
    allocate(InputRestraints(nrestraints))

    if( .not. prmfile_first_line(fin) ) call ffdev_utils_exit(DEV_ERR,1,'Unable to rewind restraints!')
    do i=1,nrestraints
        associate(rst => InputRestraints(i))
            if( .not. prmfile_get_field_on_line(fin,field) ) goto 100
            select case(field)
                case('B')
                    natoms = 2
                case('A')
                    natoms = 3
                case('D')
                    natoms = 4
                case default
                    call ffdev_utils_exit(DEV_ERR,1,'Unknown restraint type: '//trim(field))
            end select
            rst%cvtype = field(1:1)

            if( .not. prmfile_get_field_on_line(fin,field) ) goto 100
            keep = field == 'KEEP'
            rst%scan = field == 'SCAN'
            if( rst%scan ) then
                if( rst%cvtype /= 'D' ) then
                    call ffdev_utils_exit(DEV_ERR,1,'Only dihedral restraints support SCAN.')
                end if
                rst%trg_value = 0.0_DEVDP
            else if( .not. keep ) then
                if( verify(trim(field),'0123456789.+-EeDd') /= 0 ) goto 100
                read(field,*,iostat=ios) rst%trg_value
                if( ios /= 0 ) goto 100
                if( rst%cvtype /= 'B' ) rst%trg_value = rst%trg_value * DEV_D2R
            end if

            do j=1,natoms
                if( .not. prmfile_get_field_on_line(fin,field) ) goto 100
                if( verify(trim(field),'0123456789') /= 0 ) goto 100
                read(field,*,iostat=ios) atoms(j)
                if( ios /= 0 ) goto 100
                if( atoms(j) < 1 .or. atoms(j) > geo%natoms ) then
                    call ffdev_utils_exit(DEV_ERR,1,'Restraint atom index out of range!')
                end if
            end do
            if( prmfile_get_field_on_line(fin,field) ) goto 100
            rst%ai = atoms(1:natoms)
            if( keep ) then
                cv%cvtype = rst%cvtype
                cv%ai => atoms(1:natoms)
                rst%trg_value = ffdev_restraints_cv_value(geo%crd,cv)
            end if
        end associate
        if( i < nrestraints ) then
            if( .not. prmfile_next_line(fin) ) goto 100
        end if
    end do
    write(DEV_OUT,'(a,i0)') 'Number of input restraints = ',nrestraints
    return

100 write(DEV_OUT,'(a,i0)') 'Invalid [restraints] entry ',i
    call ffdev_utils_exit(DEV_ERR,1,'Expected a real value, KEEP or SCAN (dihedrals only), followed by atom indices.')

end subroutine ffdev_genpoints_read_restraints

!===============================================================================

end module ffdev_genpoints_control
