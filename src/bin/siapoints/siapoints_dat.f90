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

module ffdev_siapoints_dat

use ffdev_sizes, only: MAX_PATH
use ffdev_err_energy, only: REF_EXPLICIT,REF_CENTERED,REF_GROUP_CENTERED,REF_NAMES
implicit none

! ------------------------------------------------------------------------------

!=== [files] ====================================================================

character(MAX_PATH) :: PointsDir        = 'selected'
character(MAX_PATH) :: MetricsName      = 'metrics.dat'
character(MAX_PATH) :: ParametersName   = 'parameters.dat'

!=== [control] =================================================================

integer             :: ReferenceMode = REF_EXPLICIT
character(MAX_PATH) :: Design       = 'd-optimal'   ! d-optimal or e-optimal
integer             :: FinalSize    = -1            ! < 0 == base points
integer             :: BatchSize    = 100
logical             :: KeepBase     = .false.

! ------------------------------------------------------------------------------

end module ffdev_siapoints_dat
