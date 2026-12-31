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

module ffdev_siapoints_control
    use ffdev_siapoints_dat
    use ffdev_variables, only: DEV_OUT,DEV_ERR
    use ffdev_utils, only: ffdev_utils_exit
    use ffdev_control_utils
    use ffdev_constants, only: CND_GT
    use prmfile
    implicit none
    private
    public :: ffdev_siapoints_ctrl_files,ffdev_siapoints_ctrl_control

contains

!===============================================================================
! subroutine ffdev_siapoints_ctrl_files
! Read and validate output paths from the open MAIN group in fin.
!===============================================================================

subroutine ffdev_siapoints_ctrl_files(fin)

    type(PRMFILE_TYPE),intent(inout) :: fin
    ! --------------------------------------------------------------------------

    call ffdev_ctrl_open_section(fin,'files')
    call ffdev_ctrl_read_stritem(fin,'Selected points directory (points)',PointsDir)
    call ffdev_ctrl_read_stritem(fin,'Metrics file (metrics)',MetricsName)
    call ffdev_ctrl_read_stritem(fin,'Parameters file (parameters)',ParametersName)

    if( PointsDir == MetricsName ) call ffdev_utils_exit(DEV_ERR,1,'Specify separate points and metrics paths.')
    if( ParametersName == PointsDir .or. ParametersName == MetricsName ) then
        call ffdev_utils_exit(DEV_ERR,1,'Specify a separate parameters path from points and metrics paths.')
    end if

end subroutine ffdev_siapoints_ctrl_files

!===============================================================================
! subroutine ffdev_siapoints_ctrl_control
! Read and validate selection settings from the open MAIN group in fin.
!===============================================================================

subroutine ffdev_siapoints_ctrl_control(fin)

    use ffdev_parameters_dat, only: OnlyDefinedDihItems

    type(PRMFILE_TYPE),intent(inout) :: fin
    ! --------------------------------------------------------------------------

    call ffdev_ctrl_open_section(fin,'control')
    call ffdev_ctrl_read_keyitem(fin,'Energy reference (reference)',REF_NAMES,ReferenceMode)
    call ffdev_ctrl_read_stritem(fin,'Design (design)',Design)
    call ffdev_ctrl_read_integer(fin,'Number of selected points (finalsize)',FinalSize,'I12')
    call ffdev_ctrl_read_integer(fin,'Reporting interval (batchsize)',BatchSize,'I12')
    call ffdev_ctrl_read_logical(fin,'Keep base points (keepbase)',KeepBase)
    call ffdev_ctrl_read_logical(fin,'Use defined dih items (dih_only_defined)',OnlyDefinedDihItems)

    if( Design /= 'd-optimal' .and. Design /= 'e-optimal' ) then
        call ffdev_utils_exit(DEV_ERR,1,'design must be d-optimal or e-optimal.')
    end if
    if( FinalSize == 0 ) call ffdev_utils_exit(DEV_ERR,1,'finalsize cannot be zero.')
    call ffdev_ctrl_check_integer('control','batchsize',BatchSize,0,CND_GT)

end subroutine ffdev_siapoints_ctrl_control

!===============================================================================

end module ffdev_siapoints_control
