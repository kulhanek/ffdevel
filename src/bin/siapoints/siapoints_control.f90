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
    use ffdev_utils, only: ffdev_utils_exit,ffdev_utils_heading
    use prmfile
    implicit none
    private
    public :: ffdev_siapoints_ctrl_files,ffdev_siapoints_ctrl_control

contains

!===============================================================================
! subroutine ffdev_siapoints_ctrl_files
!===============================================================================

subroutine ffdev_siapoints_ctrl_files(fin)

    type(PRMFILE_TYPE)  :: fin
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(/,a)') '=== [files] ===================================================================='

    if(.not. prmfile_open_section(fin,'files')) then
        write (DEV_OUT,15) trim(PointsDir)
        write (DEV_OUT,25) trim(MetricsName)
        write (DEV_OUT,35) trim(ParametersName)
        return
    end if

    if( prmfile_get_string_by_key(fin,'points', PointsDir)) then
        write (DEV_OUT,10) trim(PointsDir)
    else
        write (DEV_OUT,15) trim(PointsDir)
    end if

    if( prmfile_get_string_by_key(fin,'metrics', MetricsName)) then
        write (DEV_OUT,20) trim(MetricsName)
    else
        write (DEV_OUT,25) trim(MetricsName)
    end if

    if( PointsDir == MetricsName ) call ffdev_utils_exit(DEV_ERR,1,'Specify separate points and metrics paths.')

    if( prmfile_get_string_by_key(fin,'parameters', ParametersName)) then
        write (DEV_OUT,30) trim(ParametersName)
    else
        write (DEV_OUT,35) trim(ParametersName)
    end if

    if( ParametersName == PointsDir .or. ParametersName == MetricsName ) then
        call ffdev_utils_exit(DEV_ERR,1,'Specify a separate parameters path from points and metrics paths.')
    end if

10 format('Selected points directory (points)     = ',a)
15 format('Selected points directory (points)     = ',a22,'        (default)')
20 format('Metrics file (metrics)                 = ',a)
25 format('Metrics file (metrics)                 = ',a22,'        (default)')
30 format('Parameters file (parameters)           = ',a)
35 format('Parameters file (parameters)           = ',a22,'        (default)')

end subroutine

!===============================================================================
! subroutine ffdev_siapoints_ctrl_control
!===============================================================================

subroutine ffdev_siapoints_ctrl_control(fin)

    use ffdev_parameters_dat

    type(PRMFILE_TYPE) :: fin
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(/,a)') '=== [control] =================================================================='

    if(.not. prmfile_open_section(fin,'control')) then
        write (DEV_OUT,15) trim(EnergyMode)
        write (DEV_OUT,55) trim(Design)
        write (DEV_OUT,25) FinalSize
        write (DEV_OUT,35) BatchSize
        write (DEV_OUT,45) prmfile_onoff(KeepBase)
        write(DEV_OUT,65) prmfile_onoff(OnlyDefinedDihItems)
        return
    end if

    if( prmfile_get_string_by_key(fin,'energymode',EnergyMode) ) then
        write (DEV_OUT,10) trim(EnergyMode)
    else
        write (DEV_OUT,15) trim(EnergyMode)
    end if

    if( prmfile_get_string_by_key(fin,'design',Design) ) then
        write (DEV_OUT,50) trim(Design)
    else
        write (DEV_OUT,55) trim(Design)
    end if

    if( Design /= 'd-optimal' .and. Design /= 'e-optimal' ) then
        call ffdev_utils_exit(DEV_ERR,1,'design must be d-optimal or e-optimal.')
    end if

    if( prmfile_get_integer_by_key(fin,'finalsize', FinalSize)) then
        write (DEV_OUT,20) FinalSize
    else
        write (DEV_OUT,25) FinalSize
    end if
    if( FinalSize == 0 ) call ffdev_utils_exit(DEV_ERR,1,'finalsize cannot be zero.')

     if( prmfile_get_integer_by_key(fin,'batchsize', BatchSize)) then
        write (DEV_OUT,30) BatchSize
    else
        write (DEV_OUT,35) BatchSize
    end if
    if( BatchSize < 1 ) call ffdev_utils_exit(DEV_ERR,1,'batchsize must be positive.')

     if( prmfile_get_logical_by_key(fin,'keepbase', KeepBase)) then
        write (DEV_OUT,40) prmfile_onoff(KeepBase)
    else
        write (DEV_OUT,45) prmfile_onoff(KeepBase)
    end if

    if( prmfile_get_logical_by_key(fin,'dih_only_defined', OnlyDefinedDihItems)) then
        write(DEV_OUT,60) prmfile_onoff(OnlyDefinedDihItems)
    else
        write(DEV_OUT,65) prmfile_onoff(OnlyDefinedDihItems)
    end if

10 format('Energy mode (energymode)                  = ',a12)
15 format('Energy mode (energymode)                  = ',a12,'                (default)')

50 format('Design (design)                           = ',a12)
55 format('Design (design)                           = ',a12,'                (default)')

20 format('Number of selected points (finalsize)     = ',i12)
25 format('Number of selected points (finalsize)     = ',i12,'                (default)')

30 format('Reporting interval (batchsize)            = ',i12)
35 format('Reporting interval (batchsize)            = ',i12,'                (default)')

40 format('Keep base points (keepbase)               = ',a12)
45 format('Keep base points (keepbase)               = ',a12,'                (default)')

60 format ('Use defined dih items (dih_only_defined) = ',a12)
65 format ('Use defined dih items (dih_only_defined) = ',a12,'                (default)')

end subroutine

!===============================================================================

end module ffdev_siapoints_control
