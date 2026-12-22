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

module ffdev_solvents_dat

use ffdev_constants
use ffdev_variables
use ffdev_topology_dat

! ------------------------------------------------------------------------------

type SolventType
    character(len=MAX_PATH) :: name
    contains
        ! executive methods
        procedure           :: init_solvene
        procedure           :: load_solvene
        procedure           :: calc_solvene_energy
        procedure           :: calc_solvene_gradient
        procedure           :: calc_solvene_hessian
end type SolventType

! ------------------------------------------------------------------------------

type SolventTypePtr
    class(SolventType),pointer   :: Solvent
end type SolventTypePtr

! ------------------------------------------------------------------------------

integer                             :: NumOfSolvents = 0   ! number of defined solvents
type(SolventTypePtr),allocatable    :: SolventList(:)      ! list of solvents

contains
!===============================================================================
! Subroutine:  init_solvene
!===============================================================================

subroutine init_solvene(mysol)

    implicit none
    class(SolventType)  :: mysol
    ! --------------------------------------------------------------------------

    mysol%name   = ''

end subroutine init_solvene

!===============================================================================
! Subroutine:  load_solvene
!===============================================================================

subroutine load_solvene(mysol,fin)

    use prmfile
    use ffdev_utils

    implicit none
    class(SolventType)  :: mysol
    type(PRMFILE_TYPE)  :: fin
    ! --------------------------------------------
    character(len=MAX_PATH) :: tmp_name
    integer                 :: i
    ! --------------------------------------------------------------------------

    if( prmfile_get_string_by_key(fin,'name', tmp_name)) then
        write(DEV_OUT,100) tmp_name
    else
        call ffdev_utils_exit(DEV_ERR,1,'Solvent name is mandatory setup!')
    end if

    ! solvent name must be unique
    do i=1,NumOfSolvents
        if( trim(SolventList(i)%Solvent%name) .eq. trim(tmp_name) ) then
            call ffdev_utils_exit(DEV_ERR,1,'The solvent with the name already exists!')
        end if
    end do

    mysol%name = tmp_name

100  format ('Solvent name (name)                    = ',a12)

end subroutine load_solvene

!===============================================================================
! Subroutine: calc_solvene_energy
!===============================================================================

subroutine calc_solvene_energy(mysol,top,geo)

    use ffdev_topology_dat
    use ffdev_geometry_dat

    implicit none
    class(SolventType)  :: mysol
    type(TOPOLOGY)      :: top
    type(GEOMETRY)      :: geo
    ! --------------------------------------------------------------------------

    ! disable unused variable warning
    ignored_arg__ = same_type_as(mysol,mysol)
    ignored_arg__ = same_type_as(top,top)
    ignored_arg__ = same_type_as(geo,geo)

end subroutine calc_solvene_energy

!===============================================================================
! Subroutine: calc_solvene_gradient
!===============================================================================

subroutine calc_solvene_gradient(mysol,top,geo)

    use ffdev_topology_dat
    use ffdev_geometry_dat

    implicit none
    class(SolventType)  :: mysol
    type(TOPOLOGY)      :: top
    type(GEOMETRY)      :: geo
    ! --------------------------------------------------------------------------

    ! disable unused variable warning
    ignored_arg__ = same_type_as(mysol,mysol)
    ignored_arg__ = same_type_as(top,top)
    ignored_arg__ = same_type_as(geo,geo)

end subroutine calc_solvene_gradient

!===============================================================================
! Subroutine: calc_solvene_hessian
!===============================================================================

subroutine calc_solvene_hessian(mysol,top,geo,parts)

    use ffdev_topology_dat
    use ffdev_geometry_dat

    use ffdev_utils

    implicit none
    real(DEVDP),optional :: parts(:,:,:,:,:)
    class(SolventType)  :: mysol
    type(TOPOLOGY)      :: top
    type(GEOMETRY)      :: geo
    ! --------------------------------------------------------------------------

    if( present(parts) ) call ffdev_utils_exit(DEV_ERR,1,'Solvent Hessian decomposition unavailable!')

    ! disable unused variable warning
    ignored_arg__ = same_type_as(mysol,mysol)
    ignored_arg__ = same_type_as(top,top)
    ignored_arg__ = same_type_as(geo,geo)

end subroutine calc_solvene_hessian

! ------------------------------------------------------------------------------

end module ffdev_solvents_dat
