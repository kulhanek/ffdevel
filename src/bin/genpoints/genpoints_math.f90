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
! WARRANTY without even the implied warranty of MERCHANTABILITY or FITNESS
! FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with FFDevel. If not, see <http://www.gnu.org/licenses/>.
! ==============================================================================

module ffdev_genpoints_maths

use ffdev_sizes, only: DEVDP
use ffdev_variables, only: DEV_ERR
implicit none

contains

! ------------------------------------------------------------------------------

subroutine sobol_sequence(ndim,nbits,scramble,output)

    use iso_c_binding, only: c_int, c_double
    use ffdev_utils, only: ffdev_utils_exit

    implicit none
    integer, intent(in)                     :: ndim, nbits
    logical, intent(in)                     :: scramble
    real(DEVDP), allocatable, intent(out)   :: output(:,:)
    integer(c_int), allocatable             :: shift(:)
    integer                                 :: n, status

    interface
        integer(c_int) function fill_sobol(dim,bits,mask,values) bind(C,name='genpoints_fill_sobol')
            import c_int, c_double
            integer(c_int), value      :: dim, bits
            integer(c_int), intent(in) :: mask(*)
            real(c_double), intent(out) :: values(*)
        end function
    end interface
    ! --------------------------------------------------------------------------

    if( ndim < 0 .or. nbits < 1 .or. nbits >= digits(0_c_int) ) then
        call ffdev_utils_exit(DEV_ERR,1,'Invalid Sobol dimension or bit count!')
    end if

    n = 2**nbits
    if( ndim == 0 ) n = 1
    allocate(output(ndim,n),shift(ndim),stat=status)
    if( status /= 0 ) call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate Sobol sequence!')
    if( ndim == 0 ) return

    ! Optional random digital shift, shared by all points in each dimension.
    shift = 0
    if( scramble ) then
        call random_number(output(:,1))
        shift = int(output(:,1)*n,c_int)
    end if
    status = fill_sobol(ndim,nbits,shift,output)
    if( status == 1 ) call ffdev_utils_exit(DEV_ERR,1,'Too many dimensions for the Sobol direction table!')
    if( status /= 0 ) call ffdev_utils_exit(DEV_ERR,1,'Unable to generate Sobol sequence!')

end subroutine sobol_sequence

! ------------------------------------------------------------------------------

end module ffdev_genpoints_maths
