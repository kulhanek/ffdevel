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

module ffdev_control_utils

use ffdev_variables

implicit none
private :: control_key,keyitem_name
contains

! ==============================================================================
! function control_key
! ==============================================================================

function control_key(name) result(key)

    implicit none
    character(*),intent(in) :: name
    character(len(name))    :: key
    ! -------------------------------------------
    integer                 :: pos
    ! --------------------------------------------------------------------------

    ! Accept either a plain keyword or a display label ending in (keyword).
    key = name
    pos = index(name,'(',back=.true.)
    if( pos > 0 .and. len_trim(name) > pos+1 ) then
        if( name(len_trim(name):len_trim(name)) == ')' ) key = name(pos+1:len_trim(name)-1)
    end if

end function control_key

!===============================================================================
! Subroutine:   ffdev_ctrl_print_default_logical
!===============================================================================

subroutine ffdev_ctrl_print_default_logical(name, value)

    use prmfile
    use ffdev_constants

    implicit none
    character(*)                        :: name
    logical                             :: value
    ! --------------------------------------------
    character(len=37)                   :: buf2
    ! --------------------------------------------------------------------------

    buf2 = name

    ! setup format string
    write(DEV_OUT,15) adjustl(buf2), prmfile_onoff(value)

15 format(A37,1X,'=',1X,A12,19X,'(default)')

end subroutine ffdev_ctrl_print_default_logical

!===============================================================================
! Subroutine:   ffdev_ctrl_print_default_real8
!===============================================================================

subroutine ffdev_ctrl_print_default_real8(name, value, fmt)

    use prmfile
    use ffdev_constants

    implicit none
    character(*)                        :: name
    real(DEVDP)                         :: value
    character(*)                        :: fmt
    ! --------------------------------------------
    character(len=37)                   :: buf2
    character(len=30)                   :: buf3
    ! --------------------------------------------------------------------------

    buf2 = name
    write(buf3,'('//trim(fmt)//')') value

    ! setup format string
    write(DEV_OUT,15) adjustl(buf2), buf3

15 format(A37,1X,'=',1X,A30,1X,'(default)')

end subroutine ffdev_ctrl_print_default_real8

!===============================================================================
! Subroutine:   ffdev_ctrl_print_default_integer
!===============================================================================

subroutine ffdev_ctrl_print_default_integer(name, value, fmt)

    use prmfile
    use ffdev_constants

    implicit none
    character(*)                        :: name
    integer                             :: value
    character(*)                        :: fmt
    ! --------------------------------------------
    character(len=37)                   :: buf2
    character(len=30)                   :: buf3
    ! --------------------------------------------------------------------------

    buf2 = name
    write(buf3,'('//trim(fmt)//')') value

    ! setup format string
    write(DEV_OUT,15) adjustl(buf2), buf3

15 format(A37,1X,'=',1X,A12,19X,'(default)')

end subroutine ffdev_ctrl_print_default_integer

!===============================================================================
! Subroutine:  ffdev_ctrl_print_default_stritem
!===============================================================================

subroutine ffdev_ctrl_print_default_stritem(sname,svalue)

    use ffdev_constants

    implicit none
    character(*)                        :: sname
    character(*)                        :: svalue
    character(len=37)                   :: buff
    ! --------------------------------------------------------------------------

    buff = sname
    write(DEV_OUT,15) adjustl(buff),repeat(' ',max(0,30-len_trim(svalue))),trim(svalue)

15 format(A37,' = ',A,A,' (default)')

end subroutine ffdev_ctrl_print_default_stritem

!===============================================================================
! Subroutine:  ffdev_ctrl_read_stritem
!===============================================================================

subroutine ffdev_ctrl_read_stritem(prm_fin,sname,svalue)

    use prmfile
    use ffdev_constants

    implicit none
    type(PRMFILE_TYPE),intent(inout)    :: prm_fin
    character(*)                        :: sname
    character(*)                        :: svalue
    character(len=37)                   :: buff
    ! --------------------------------------------------------------------------

    buff = sname
    if( prmfile_get_string_by_key(prm_fin,control_key(sname),svalue) ) then
        write(DEV_OUT,10) adjustl(buff),repeat(' ',max(0,40-len_trim(svalue))),trim(svalue)
    else
        call ffdev_ctrl_print_default_stritem(sname,svalue)
    end if

10 format(A37,' = ',A,A)

end subroutine ffdev_ctrl_read_stritem

!===============================================================================
! function keyitem_name
!===============================================================================

function keyitem_name(sname,names,value) result(item)

    use ffdev_constants
    use ffdev_utils

    implicit none
    character(*),intent(in) :: sname,names(0:)
    integer,intent(in)      :: value
    character(len(names))   :: item
    ! --------------------------------------------------------------------------

    ! The first entry in the name table corresponds to option zero.
    if( value .lt. 0 .or. value .ge. size(names) ) then
        call ffdev_utils_exit(DEV_ERR,1,'Invalid default index for '//trim(control_key(sname))//'!')
    end if
    item = names(value)

end function keyitem_name

!===============================================================================
! subroutine ffdev_ctrl_print_default_keyitem
!===============================================================================

subroutine ffdev_ctrl_print_default_keyitem(sname,names,value)

    implicit none
    character(*),intent(in) :: sname,names(0:)
    integer,intent(in)      :: value
    ! --------------------------------------------------------------------------

    call ffdev_ctrl_print_default_stritem(sname,keyitem_name(sname,names,value))

end subroutine ffdev_ctrl_print_default_keyitem

!===============================================================================
! subroutine ffdev_ctrl_read_keyitem
!===============================================================================

subroutine ffdev_ctrl_read_keyitem(prm_fin,sname,names,value)

    use prmfile
    use ffdev_constants
    use ffdev_utils

    implicit none
    type(PRMFILE_TYPE),intent(inout) :: prm_fin
    character(*),intent(in)          :: sname,names(0:)
    integer,intent(inout)            :: value
    ! -------------------------------------------
    character(len=PRMFILE_MAX_VALUE) :: item
    integer                          :: i
    ! --------------------------------------------------------------------------

    ! Read the full token so a longer invalid name cannot match a truncated prefix.
    item = keyitem_name(sname,names,value)
    call ffdev_ctrl_read_stritem(prm_fin,sname,item)
    do i=0,ubound(names,1)
        if( item .eq. names(i) ) then
            value = i
            return
        end if
    end do
    call ffdev_utils_exit(DEV_ERR,1,'Unknown value for '//trim(control_key(sname))//'! Found "'//trim(item)//'".')

end subroutine ffdev_ctrl_read_keyitem

!===============================================================================
! Subroutine:   ffdev_ctrl_read_logical
!===============================================================================

subroutine ffdev_ctrl_read_logical(prm_fin, name, value)

    use prmfile
    use ffdev_constants

    implicit none
    type(PRMFILE_TYPE),intent(inout)    :: prm_fin
    character(*)                        :: name
    logical                             :: value
    ! --------------------------------------------
    logical                             :: defval
    character(len=37)                   :: buf2
    ! --------------------------------------------------------------------------

    ! read value
    defval = prmfile_get_logical_by_key(prm_fin,control_key(name),value)

    buf2 = name

    ! setup format string
    if( defval ) then
        write(DEV_OUT,10) adjustl(buf2), prmfile_onoff(value)
    else
        write(DEV_OUT,15) adjustl(buf2), prmfile_onoff(value)
    end if

10 format(A37,1X,'=',1X,A12)
15 format(A37,1X,'=',1X,A12,19X,'(default)')

end subroutine ffdev_ctrl_read_logical

!===============================================================================
! Subroutine:   ffdev_ctrl_read_real8
!===============================================================================

subroutine ffdev_ctrl_read_real8(prm_fin, name, value, fmt)

    use prmfile
    use ffdev_constants

    implicit none
    type(PRMFILE_TYPE),intent(inout)    :: prm_fin
    character(*)                        :: name
    real(DEVDP)                         :: value
    character(*)                        :: fmt
    ! --------------------------------------------
    logical                             :: defval
    character(len=37)                   :: buf2
    character(len=30)                   :: buf3
    ! --------------------------------------------------------------------------

    ! read value
    defval = prmfile_get_real8_by_key(prm_fin,control_key(name),value)

    buf2 = name
    write(buf3,'('//trim(fmt)//')') value

    ! setup format string
    if( defval ) then
        write(DEV_OUT,10) adjustl(buf2), trim(buf3)
    else
        write(DEV_OUT,15) adjustl(buf2), buf3
    end if

10 format(A37,1X,'=',1X,A)
15 format(A37,1X,'=',1X,A30,1X,'(default)')

end subroutine ffdev_ctrl_read_real8

!===============================================================================
! Subroutine:   ffdev_ctrl_check_real8
!===============================================================================

subroutine ffdev_ctrl_check_real8(sec,name,value,testv,cond,fmt)

    use prmfile
    use ffdev_constants
    use ffdev_utils

    implicit none
    character(*)                        :: sec
    character(*)                        :: name
    real(DEVDP)                         :: value
    real(DEVDP)                         :: testv
    integer                             :: cond
    character(*)                        :: fmt
    ! -------------------------------------------
    character(len=MAX_PATH)             :: buffer
    character(len=37)                   :: buf1,buf2
    ! --------------------------------------------------------------------------

    write(buf1,'('//trim(fmt)//')') value
    write(buf2,'('//trim(fmt)//')') testv

    select case(cond)
        case(CND_GT)
            if( value .le. testv ) then
                write(buffer,10) trim(sec),trim(name),trim(adjustl(buf1)),trim(adjustl(buf2))
                call ffdev_utils_exit(DEV_OUT,1,trim(buffer))
            end if
        case(CND_GE)
            if( value .lt. testv ) then
                write(buffer,20) trim(sec),trim(name),trim(adjustl(buf1)),trim(adjustl(buf2))
                call ffdev_utils_exit(DEV_OUT,1,trim(buffer))
            end if
         case(CND_LT)
            if( value .ge. testv ) then
                write(buffer,30) trim(sec),trim(name),trim(adjustl(buf1)),trim(adjustl(buf2))
                call ffdev_utils_exit(DEV_OUT,1,trim(buffer))
            end if
        case(CND_LE)
            if( value .gt. testv ) then
                write(buffer,40) trim(sec),trim(name),trim(adjustl(buf1)),trim(adjustl(buf2))
                call ffdev_utils_exit(DEV_OUT,1,trim(buffer))
            end if
        case(CND_EQ)
            if( value .ne. testv ) then
                write(buffer,50) trim(sec),trim(name),trim(adjustl(buf1)),trim(adjustl(buf2))
                call ffdev_utils_exit(DEV_OUT,1,trim(buffer))
            end if
        case(CND_NE)
            if( value .eq. testv ) then
                write(buffer,60) trim(sec),trim(name),trim(adjustl(buf1)),trim(adjustl(buf2))
                call ffdev_utils_exit(DEV_OUT,1,trim(buffer))
            end if
    end select

 10 format('[',A,']',1X,A,1X,'parameter: ',A,' value has to be grater than ',A)
 20 format('[',A,']',1X,A,1X,'parameter: ',A,' value has to be grater than or equal to ',A)
 30 format('[',A,']',1X,A,1X,'parameter: ',A,' value has to be lesser than ',A)
 40 format('[',A,']',1X,A,1X,'parameter: ',A,' value has to be lesser than or equal to ',A)
 50 format('[',A,']',1X,A,1X,'parameter: ',A,' value has to equal to ',A)
 60 format('[',A,']',1X,A,1X,'parameter: ',A,' value does not have to be ',A)

end subroutine ffdev_ctrl_check_real8

!===============================================================================
! Subroutine:   ffdev_ctrl_read_integer
!===============================================================================

subroutine ffdev_ctrl_read_integer(prm_fin, name, value, fmt)

    use prmfile
    use ffdev_constants

    implicit none
    type(PRMFILE_TYPE),intent(inout)    :: prm_fin
    character(*)                        :: name
    integer                             :: value
    character(*)                        :: fmt
    ! --------------------------------------------
    logical                             :: defval
    character(len=37)                   :: buf2
    character(len=30)                   :: buf3
    ! --------------------------------------------------------------------------

    ! read value
    defval = prmfile_get_integer_by_key(prm_fin,control_key(name),value)

    buf2 = name
    write(buf3,'('//trim(fmt)//')') value

    ! setup format string
    if( defval ) then
        write(DEV_OUT,10) adjustl(buf2), buf3
    else
        write(DEV_OUT,15) adjustl(buf2), buf3
    end if

10 format(A37,1X,'=',1X,A12)
15 format(A37,1X,'=',1X,A12,19X,'(default)')

end subroutine ffdev_ctrl_read_integer

!===============================================================================
! subroutine ffdev_ctrl_open_section
!===============================================================================

subroutine ffdev_ctrl_open_section(prm_fin,name,found)

    use prmfile
    use ffdev_constants

    implicit none
    type(PRMFILE_TYPE),intent(inout) :: prm_fin
    character(*),intent(in)          :: name
    logical,optional,intent(out)     :: found
    ! -------------------------------------------
    logical                          :: opened
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(/,a)') '=== ['//trim(name)//'] '//repeat('=',max(0,73-len_trim(name)))
    ! A missing section leaves no current section. Subsequent reads print defaults.
    opened = prmfile_open_section(prm_fin,name)
    if( present(found) ) found = opened

end subroutine ffdev_ctrl_open_section

!===============================================================================
! subroutine ffdev_ctrl_read_positive_integer
!===============================================================================

subroutine ffdev_ctrl_read_positive_integer(prm_fin,name,value)

    use prmfile
    use ffdev_constants
    use ffdev_utils

    implicit none
    type(PRMFILE_TYPE),intent(inout) :: prm_fin
    character(*),intent(in)          :: name
    integer,intent(inout)            :: value
    ! --------------------------------------------------------------------------

    call ffdev_ctrl_read_integer(prm_fin,name,value,'I12')
    if( value .le. 0 ) call ffdev_utils_exit(DEV_ERR,1,trim(control_key(name))//' must be positive!')

end subroutine ffdev_ctrl_read_positive_integer

!===============================================================================
! subroutine ffdev_ctrl_read_positive_real8
!===============================================================================

subroutine ffdev_ctrl_read_positive_real8(prm_fin,name,value,unit_interval,fmt)

    use prmfile
    use ffdev_constants
    use ffdev_utils
    use ieee_arithmetic

    implicit none
    type(PRMFILE_TYPE),intent(inout) :: prm_fin
    character(*),intent(in)          :: name
    real(DEVDP),intent(inout)        :: value
    logical,optional,intent(in)      :: unit_interval
    character(*),optional,intent(in) :: fmt
    ! --------------------------------------------------------------------------

    if( present(fmt) ) then
        call ffdev_ctrl_read_real8(prm_fin,name,value,fmt)
    else
        call ffdev_ctrl_read_real8(prm_fin,name,value,'ES16.8')
    end if
    if( .not. ieee_is_finite(value) ) call ffdev_utils_exit(DEV_ERR,1,trim(control_key(name))//' must be finite!')
    if( value .le. 0.0d0 ) call ffdev_utils_exit(DEV_ERR,1,trim(control_key(name))//' must be positive!')
    if( present(unit_interval) ) then
        if( unit_interval .and. value .ge. 1.0d0 ) then
            call ffdev_utils_exit(DEV_ERR,1,trim(control_key(name))//' must be below one!')
        end if
    end if

end subroutine ffdev_ctrl_read_positive_real8

!===============================================================================
! Subroutine:   ffdev_ctrl_check_integer_in_range
!===============================================================================

subroutine ffdev_ctrl_check_integer_in_range(sec,name,value,minv,maxv)

    use prmfile
    use ffdev_constants
    use ffdev_utils

    implicit none
    character(*)                        :: sec
    character(*)                        :: name
    integer                             :: value
    integer                             :: minv
    integer                             :: maxv
    ! -------------------------------------------
    character(len=MAX_PATH)         :: buffer
    character(len=37)                   :: buf1,buf2,buf3
    ! --------------------------------------------------------------------------

    write(buf1,'(I12)') value
    write(buf2,'(I12)') minv
    write(buf3,'(I12)') maxv

    if( (value .lt. minv) .or. (value .gt. maxv) ) then
        write(buffer,10) trim(sec),trim(name),trim(adjustl(buf1)),trim(adjustl(buf2)),trim(adjustl(buf3))
        call ffdev_utils_exit(DEV_OUT,1,trim(buffer))
    end if

 10 format('[',A,']',1X,A,1X,'parameter: ',A,' value is out-of-allowed range: ',A,'-',A)

end subroutine ffdev_ctrl_check_integer_in_range

!===============================================================================
! Subroutine:   ffdev_ctrl_check_integer
!===============================================================================

subroutine ffdev_ctrl_check_integer(sec,name,value,testv,cond)

    use prmfile
    use ffdev_constants
    use ffdev_utils

    implicit none
    character(*)                        :: sec
    character(*)                        :: name
    integer                             :: value
    integer                             :: testv
    integer                             :: cond
    ! -------------------------------------------
    character(len=MAX_PATH)         :: buffer
    character(len=37)                   :: buf1,buf2
    ! --------------------------------------------------------------------------

    write(buf1,'(I12)') value
    write(buf2,'(I12)') testv

    select case(cond)
        case(CND_GT)
            if( value .le. testv ) then
                write(buffer,10) trim(sec),trim(name),trim(adjustl(buf1)),trim(adjustl(buf2))
                call ffdev_utils_exit(DEV_OUT,1,trim(buffer))
            end if
        case(CND_GE)
            if( value .lt. testv ) then
                write(buffer,20) trim(sec),trim(name),trim(adjustl(buf1)),trim(adjustl(buf2))
                call ffdev_utils_exit(DEV_OUT,1,trim(buffer))
            end if
         case(CND_LT)
            if( value .ge. testv ) then
                write(buffer,30) trim(sec),trim(name),trim(adjustl(buf1)),trim(adjustl(buf2))
                call ffdev_utils_exit(DEV_OUT,1,trim(buffer))
            end if
        case(CND_LE)
            if( value .gt. testv ) then
                write(buffer,40) trim(sec),trim(name),trim(adjustl(buf1)),trim(adjustl(buf2))
                call ffdev_utils_exit(DEV_OUT,1,trim(buffer))
            end if
        case(CND_EQ)
            if( value .ne. testv ) then
                write(buffer,50) trim(sec),trim(name),trim(adjustl(buf1)),trim(adjustl(buf2))
                call ffdev_utils_exit(DEV_OUT,1,trim(buffer))
            end if
        case(CND_NE)
            if( value .eq. testv ) then
                write(buffer,60) trim(sec),trim(name),trim(adjustl(buf1)),trim(adjustl(buf2))
                call ffdev_utils_exit(DEV_OUT,1,trim(buffer))
            end if
    end select

 10 format('[',A,']',1X,A,1X,'parameter: ',A,' value has to be grater than ',A)
 20 format('[',A,']',1X,A,1X,'parameter: ',A,' value has to be grater than or equal to ',A)
 30 format('[',A,']',1X,A,1X,'parameter: ',A,' value has to be lesser than ',A)
 40 format('[',A,']',1X,A,1X,'parameter: ',A,' value has to be lesser than or equal to ',A)
 50 format('[',A,']',1X,A,1X,'parameter: ',A,' value has to equal to ',A)
 60 format('[',A,']',1X,A,1X,'parameter: ',A,' value does not have to be ',A)

end subroutine ffdev_ctrl_check_integer

!===============================================================================

end module ffdev_control_utils

