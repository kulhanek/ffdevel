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

module ffdev_amber_gbsa

use ffdev_constants
use ffdev_variables
use ffdev_topology_dat
use ffdev_solvents_dat

! ------------------------------------------------------------------------------

type, extends(SolventType) :: AMBERGBSAType

    integer     :: igb          ! only igb=5
    real(DEVDP) :: intdiel
    real(DEVDP) :: extdiel
    real(DEVDP) :: saltcon

    integer     :: gbsa         ! only 0 (no gbsa), and 1 (LCPO model) 
    real(DEVDP) :: surften

    logical     :: alpb
    real(DEVDP) :: arad

    contains
        ! executive methods
        procedure           :: init_solvene         => ffdev_amber_gbsa_init
        procedure           :: load_solvene         => ffdev_amber_gbsa_load
        procedure           :: calc_solvene_energy  => ffdev_amber_gbsa_calc_energy
end type AMBERGBSAType

contains
!===============================================================================
! Subroutine:  ffdev_amber_gbsa_init
!===============================================================================

subroutine ffdev_amber_gbsa_init(mysol)

    implicit none
    class(AMBERGBSAType)    :: mysol
    ! --------------------------------------------------------------------------

    call mysol%SolventType%init_solvene()

    mysol%igb       = 5
    mysol%gbsa      = 0
    mysol%saltcon   = 0.0d0
    mysol%alpb      = .false.
    mysol%arad      = 0.0d0

end subroutine ffdev_amber_gbsa_init

!===============================================================================
! Subroutine:  ffdev_amber_gbsa_load
!===============================================================================

subroutine ffdev_amber_gbsa_load(mysol,fin)

    use prmfile
    use ffdev_utils

    implicit none
    class(AMBERGBSAType)    :: mysol
    type(PRMFILE_TYPE)      :: fin
    ! --------------------------------------------------------------------------

    call mysol%SolventType%load_solvene(fin)

    ! if( prmfile_get_string_by_key(fin,'scale', string)) then
    !     err_item%EnergyErrorMode = ffdev_errors_utils_scale_from_string(string)
    !     write(DEV_OUT,140) ffdev_errors_utils_scale_to_string(err_item%EnergyErrorMode)
    ! else
    !     write(DEV_OUT,145) ffdev_errors_utils_scale_to_string(err_item%EnergyErrorMode)
    ! end if

    ! if( prmfile_get_logical_by_key(fin,'maxfilter', err_item%EnableMaxFilter)) then
    !     write(DEV_OUT,150) prmfile_onoff(err_item%EnableMaxFilter)
    ! else
    !     write(DEV_OUT,155) prmfile_onoff(err_item%EnableMaxFilter)
    ! end if
    ! if( prmfile_get_real8_by_key(fin,'maxvalue', err_item%MaxTargetEnergy)) then
    !     write(DEV_OUT,160) err_item%MaxTargetEnergy
    ! else
    !     write(DEV_OUT,165) err_item%MaxTargetEnergy
    ! end if

    ! if( prmfile_get_string_by_key(fin,'name', tmp_name)) then
    !     write(DEV_OUT,100) tmp_name
    ! else
    !     call ffdev_utils_exit(DEV_ERR,1,'Solvent name is mandatory setup!')
    ! end if

    ! ! solvent name must be unique
    ! do i=1,NumOfSolvents
    !     if( trim(SolventList(i)%Solvent%name) .eq. trim(tmp_name) ) then
    !         call ffdev_utils_exit(DEV_ERR,1,'The solvent with the name already exists!')
    !     end if
    ! end do



end subroutine ffdev_amber_gbsa_load

!===============================================================================
! Subroutine: ffdev_amber_gbsa_calc_energy
!===============================================================================

subroutine ffdev_amber_gbsa_calc_energy(mysol,top,geo)

    use ffdev_topology_dat
    use ffdev_geometry_dat

    implicit none
    class(AMBERGBSAType)    :: mysol
    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo

    ! --------------------------------------------------------------------------

    ! disable unused variable warning
    ignored_arg__ = same_type_as(mysol,mysol)
    ignored_arg__ = same_type_as(top,top)
    ignored_arg__ = same_type_as(geo,geo)

end subroutine ffdev_amber_gbsa_calc_energy

! ------------------------------------------------------------------------------

end module ffdev_amber_gbsa
