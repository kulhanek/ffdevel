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

use ffdev_sizes, only: DEVDP
use ffdev_variables, only: DEV_OUT, DEV_ERR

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
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(/,a)') '=== [files] ===================================================================='

    if(.not. prmfile_open_section(fin,'files')) then
        call ffdev_utils_exit(DEV_ERR,1,'[files] section not found.')
    end if

    ! topology file
    if(.not. prmfile_get_string_by_key(fin,'topology', GenTopName)) then
        call ffdev_utils_exit(DEV_ERR,1,'Topology (topology) is not specified!')
    end if
    write (DEV_OUT,10) trim(GenTopName)

    ! input file
    if(.not. prmfile_get_string_by_key(fin,'input', GenCrdName)) then
        call ffdev_utils_exit(DEV_ERR,1,'Input coordinates (input) are required!')
    end if
    write (DEV_OUT,20) trim(GenCrdName)

    ! output points
    if(.not. prmfile_get_string_by_key(fin,'output', GenOutName)) then
        write (DEV_OUT,45) trim(GenOutName)
    else
        write (DEV_OUT,40) trim(GenOutName)
    end if

    ! energy profile
    if(.not. prmfile_get_string_by_key(fin,'energy', GenENEName)) then
        write (DEV_OUT,65) trim(GenENEName)
    else
        write (DEV_OUT,60) trim(GenENEName)
    end if

    ! global point
    if(.not. prmfile_get_string_by_key(fin,'global', GenFinName)) then
        write (DEV_OUT,55) trim(GenFinName)
    else
        write (DEV_OUT,50) trim(GenFinName)
    end if

    return

10 format('Topology file (topology)               = ',a)
20 format('Initial coordinate file (input)        = ',a)
40 format('Output points (output)                 = ',a)
45 format('Output points (output)                 = ',a12,'                  (default)')
50 format('Global point (global)                  = ',a)
55 format('Global point (global)                  = ',a12,'                  (default)')
60 format('Energy profile (energy)                = ',a)
65 format('Energy profile (energy)                = ',a12,'                  (default)')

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
    character(80)       :: method
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(/,a)') '=== [points] ==================================================================='

    if( .not. prmfile_open_section(fin,'points') ) then
        select case(GeneratorMethod)
            case(GENPOINTS_SYSTEMATIC_METHOD)
                write(DEV_OUT,15) 'systematic'
            case(GENPOINTS_SOBOL_METHOD)
                write(DEV_OUT,15) 'sobol'
            case default
                call ffdev_utils_exit(DEV_ERR,1,'Unknown generator method!')
        end select
        write(DEV_OUT,25) prmfile_onoff(PerturbSiblings)
        write(DEV_OUT,35) BasePerturbation
        write(DEV_OUT,45) RandomPerturbation
        return
    else
        if( prmfile_get_string_by_key(fin,'method',method) ) then
            write(DEV_OUT,10) trim(method)
        else
            method = 'systematic'
            write(DEV_OUT,15) trim(method)
        end if

        select case(method)
            case('systematic')
                GeneratorMethod = GENPOINTS_SYSTEMATIC_METHOD
            case('sobol')
                GeneratorMethod = GENPOINTS_SOBOL_METHOD
            case default
                call ffdev_utils_exit(DEV_ERR,1,'Unknown generator method!')
        end select

        if( prmfile_get_logical_by_key(fin,'siblings', PerturbSiblings)) then
            write(DEV_OUT,20) prmfile_onoff(PerturbSiblings)
        else
            write(DEV_OUT,25) prmfile_onoff(PerturbSiblings)
        end if
        if( prmfile_get_real8_by_key(fin,'basepert', BasePerturbation)) then
            write(DEV_OUT,30) BasePerturbation
        else
            write(DEV_OUT,35) BasePerturbation
        end if
        if( prmfile_get_real8_by_key(fin,'rndpert', RandomPerturbation)) then
            write(DEV_OUT,40) RandomPerturbation
        else
            write(DEV_OUT,45) RandomPerturbation
        end if
    end if

    select case(GeneratorMethod)
        case(GENPOINTS_SYSTEMATIC_METHOD)
            call read_systematic_method(fin)
        case(GENPOINTS_SOBOL_METHOD)
            call read_sobol_method(fin)
        case default
            call ffdev_utils_exit(DEV_ERR,1,'Unknown generator method!')
    end select

 10 format('Point generator method (method)        = ',A)
 15 format('Point generator method (method)        = ',A16,'              (default)')

 20 format('Perturb sibling torsions (siblings)    = ',A)
 25 format('Perturb sibling torsions (siblings)    = ',A16,'              (default)')

 30 format('Base perturbation (basepert)           = ',F16.1)
 35 format('Base perturbation (basepert)           = ',F16.1,'              (default)')

 40 format('Random perturbation (rndpert)          = ',F16.1)
 45 format('Random perturbation (rndpert)          = ',F16.1,'              (default)')

end subroutine ffdev_genpoints_ctrl_points

!===============================================================================
! subroutine read_systematic_method
!===============================================================================

subroutine read_systematic_method(fin)

    use prmfile
    use ffdev_genpoints_dat
    use ffdev_utils

    implicit none
    type(PRMFILE_TYPE)  :: fin
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(/,a)') '=== [systematic] ==============================================================='

    if( .not. prmfile_open_section(fin,'systematic') ) then
        write(DEV_OUT,15) NumOf1DPoints
        return
    end if

    if( prmfile_get_integer_by_key(fin,'nsteps', NumOf1DPoints)) then
        write(DEV_OUT,10) NumOf1DPoints
        if( NumOf1DPoints .le. 1 ) then
            call ffdev_utils_exit(DEV_ERR,1,'nsteps has to be greater than one!')
        end if
    else
        write(DEV_OUT,15) NumOf1DPoints
    end if

 10  format ('Number of CV steps (nsteps)            = ',I16)
 15  format ('Number of CV steps (nsteps)            = ',I16,'              (default)')

end subroutine read_systematic_method

!===============================================================================
! subroutine read_sobol_method
!===============================================================================

subroutine read_sobol_method(fin)

    use prmfile
    use ffdev_genpoints_dat
    use ffdev_utils

    implicit none
    type(PRMFILE_TYPE)  :: fin
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(/,a)') '=== [sobol] ===================================================================='

    if( .not. prmfile_open_section(fin,'sobol') ) then
        write(DEV_OUT,15) NumOfBits
        write(DEV_OUT,25) prmfile_onoff(Scramble)
        return
    end if

    if( prmfile_get_integer_by_key(fin,'nbits', NumOfBits)) then
        write(DEV_OUT,10) NumOfBits
        if( NumOfBits .le. 1 ) then
            call ffdev_utils_exit(DEV_ERR,1,'nbits has to be greater than one!')
        end if
    else
        write(DEV_OUT,15) NumOfBits
    end if

    if( prmfile_get_logical_by_key(fin,'scramble', Scramble)) then
        write(DEV_OUT,20) prmfile_onoff(Scramble)
    else
        write(DEV_OUT,25) prmfile_onoff(Scramble)
    end if

 10  format ('Number of bits (nbits)                = ',I16)
 15  format ('Number of bits (nbits)                = ',I16,'              (default)')

 20  format ('Scramble sequence (scramble)          = ',A16)
 25  format ('Scramble sequence (scramble)          = ',A16,'              (default)')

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
    logical             :: keep
    integer             :: i, j, natoms, ios, nrestraints
    character(256)      :: field
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(/,a)') '=== [restraints] ==============================================================='

    if( .not. prmfile_open_section(fin,'restraints') ) then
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
