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

subroutine ffdev_siapoints_ctrl_files(fin)
    type(PRMFILE_TYPE) :: fin
    logical :: found

    call ffdev_utils_heading(DEV_OUT,'[files]','=')
    if( prmfile_open_section(fin,'files') ) then
        found = prmfile_get_string_by_key(fin,'points',PointsName)
        found = prmfile_get_string_by_key(fin,'metrics',MetricsName)
    end if
    write(DEV_OUT,'(2a)') 'Selected points (points)                = ',trim(PointsName)
    write(DEV_OUT,'(2a)') 'Metrics file (metrics)                  = ',trim(MetricsName)
    if( PointsName == MetricsName ) call ffdev_utils_exit(DEV_ERR,1,'Specify different points and metrics files.')
end subroutine

subroutine ffdev_siapoints_ctrl_control(fin)
    type(PRMFILE_TYPE) :: fin
    logical :: found

    call ffdev_utils_heading(DEV_OUT,'[control]','=')
    if( .not.prmfile_open_section(fin,'control') ) call ffdev_utils_exit(DEV_ERR,1,'Missing [control] section.')
    if( .not.prmfile_get_integer_by_key(fin,'finalsize',FinalSize) ) then
        call ffdev_utils_exit(DEV_ERR,1,'Specify finalsize in [control].')
    end if
    found = prmfile_get_integer_by_key(fin,'batchsize',BatchSize)
    found = prmfile_get_logical_by_key(fin,'keepbase',KeepBase)
    if( FinalSize < 1 ) call ffdev_utils_exit(DEV_ERR,1,'finalsize must be positive.')
    if( BatchSize < 1 ) call ffdev_utils_exit(DEV_ERR,1,'batchsize must be positive.')
    write(DEV_OUT,'(a,i0)') 'Number of selected points (finalsize)  = ',FinalSize
    write(DEV_OUT,'(a,i0)') 'Reporting interval (batchsize)         = ',BatchSize
    write(DEV_OUT,'(2a)')   'Keep base points (keepbase)            = ',trim(prmfile_onoff(KeepBase))
end subroutine

end module ffdev_siapoints_control
