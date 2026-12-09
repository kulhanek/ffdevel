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

module ffdev_solvents

use ffdev_constants
use ffdev_variables

contains

!===============================================================================
! Subroutine:  calc_solvene
!===============================================================================

subroutine calc_solvene(mysol,top,geo)

    use ffdev_topology_dat, only: TOPOLOGY
    use ffdev_geometry_dat, only: GEOMETRY

    implicit none
    class(SOLVENT)      :: mysol
    type(TOPOLOGY)      :: top
    type(GEOMETRY)      :: geo
    ! --------------------------------------------------------------------------

    ! disable unused variable warning
    ignored_arg__ = same_type_as(mysol,mysol)
    ignored_arg__ = same_type_as(top,top)
    ignored_arg__ = same_type_as(geo,geo)

end subroutine calc_solvene

! ------------------------------------------------------------------------------

end module ffdev_solvents
