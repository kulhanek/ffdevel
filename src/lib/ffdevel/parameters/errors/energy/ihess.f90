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

module ffdev_err_ihess

use ffdev_constants
use ffdev_variables
use ffdev_errors_dat

!===============================================================================

type, extends(ErrorFceType) :: TypeEFTIHess

    logical         :: Decomposition
    integer         :: Realm                ! BOND_K or ANGLE_K

    contains
        ! executive methods
        procedure   :: init_errfce              => ffdev_err_ihess_init
        procedure   :: load_errfce              => ffdev_err_ihess_ctrl
        procedure   :: set_title_errfce         => ffdev_err_ihess_set_title
        procedure   :: setup_domains_errfce     => ffdev_err_ihess_setup_domains_errfce
        procedure   :: calc_errfce              => ffdev_err_ihess_error
        procedure   :: print_pts_summary_errfce => ffdev_err_ihess_summary
end type TypeEFTIHess

contains

! ==============================================================================
! subroutine ffdev_err_ihess_init
! ==============================================================================

subroutine ffdev_err_ihess_init(err_item)

    use ffdev_parameters_dat

    implicit none
    class(TypeEFTIHess)    :: err_item
    ! --------------------------------------------------------------------------

    call err_item%ErrorFceType%init_errfce()

    err_item%Decomposition    = .false.
    err_item%Realm            = REALM_BOND_K

end subroutine ffdev_err_ihess_init

! ==============================================================================
! subroutine ffdev_err_ihess_ctrl
! ==============================================================================

subroutine ffdev_err_ihess_ctrl(err_item,fin)

    use ffdev_utils
    use prmfile
    use ffdev_parameters_dat
    use ffdev_parameters

    implicit none
    class(TypeEFTIHess)     :: err_item
    type(PRMFILE_TYPE)      :: fin
    ! --------------------------------------------
    character(PRMFILE_MAX_PATH) :: realm
    ! --------------------------------------------------------------------------

    call err_item%ErrorFceType%load_errfce(fin)

    realm = ffdev_parameters_get_realm_name(err_item%Realm)

    if( prmfile_get_string_by_key(fin,'realm', realm)) then
        write(DEV_OUT,160) realm
    else
        write(DEV_OUT,165) realm
    end if

    err_item%Realm = ffdev_parameters_get_realmid(realm)

    if( prmfile_get_logical_by_key(fin,'decomposition',err_item%Decomposition) ) then
        write(DEV_OUT,170) prmfile_onoff(err_item%Decomposition)
    else
        write(DEV_OUT,175) prmfile_onoff(err_item%Decomposition)
    end if

170  format ('Hii decomposition (decomposition)      = ',a12)
175  format ('Hii decomposition (decomposition)      = ',a12,'                  (default)')
160  format ('Realm (realm)                          = ',a12)
165  format ('Realm (realm)                          = ',a12,'                  (default)')

end subroutine ffdev_err_ihess_ctrl

!===============================================================================
! Subroutine:  ffdev_err_ihess_set_title
!===============================================================================

subroutine ffdev_err_ihess_set_title(err_item)

    use ffdev_parameters_dat
    use ffdev_utils

    implicit none
    class(TypeEFTIHess)    :: err_item
    ! --------------------------------------------------------------------------

    select case(err_item%Realm)
        case(REALM_BOND_K)
            err_item%Title = 'IH(Bonds)'
        case(REALM_ANGLE_K)
            err_item%Title = 'IH(Angles)'
        case default
            call ffdev_utils_exit(DEV_ERR,1,'Unsupported realm in ffdev_err_ihess_set_title!')
    end select

end subroutine ffdev_err_ihess_set_title

!===============================================================================
! Subroutine:  ffdev_err_ihess_setup_domains_errfce
!===============================================================================

subroutine ffdev_err_ihess_setup_domains_errfce(err_item)

    implicit none
    class(TypeEFTIHess)     :: err_item
    ! --------------------------------------------------------------------------

    ignored_arg__ = same_type_as(err_item,err_item)
    errors_calc_ihess = .true.
    errors_calc_hess = .true.

end subroutine ffdev_err_ihess_setup_domains_errfce

! ==============================================================================
! subroutine ffdev_err_ihess_error
! ==============================================================================

subroutine ffdev_err_ihess_error(err_item)

    use ffdev_targetset
    use ffdev_targetset_dat
    use ffdev_utils
    use ffdev_geometry
    use ffdev_errors_dat
    use ffdev_parameters_dat

    implicit none
    class(TypeEFTIHess)     :: err_item
    ! --------------------------------------------
    integer             :: s,i,j
    real(DEVDP)         :: k1,k2,ihess_bse,ihess_ase,diff,totw,w
    ! --------------------------------------------------------------------------

    err_item%RepValue = 0.0d0

    ! calculate error
    select case(err_item%Realm)
        case(REALM_BOND_K)
            totw = 0.0d0
            ihess_bse = 0.0d0

            do s=1,nsets
                if( .not. err_item%is_set_selected(s) ) cycle
                do j=1,sets(s)%ngeos
                    associate(g => sets(s)%geo(j))
                        if( .not. g%trg_ihess_loaded ) cycle

                        do i=1,sets(s)%top%nbonds
                            if( err_item%OnlyFFOpt ) then
                                if( .not. sets(s)%top%bond_types(sets(s)%top%bonds(i)%bt)%ffoptactive ) cycle
                            end if
                            k1 = g%trg_ihess_bonds(i)
                            k2 = g%ihess_bonds(i)

                            diff = k2 - k1
                            w = g%weight
                            ihess_bse = ihess_bse + w * diff**2
                            totw = totw + w
                        end do
                    end associate
                end do
            end do

            if( totw .gt. 0.0d0 ) then
                err_item%RepValue = sqrt(ihess_bse / totw)
            end if
        case(REALM_ANGLE_K)
            totw = 0.0d0
            ihess_ase = 0.0d0

            do s=1,nsets
                if( .not. err_item%is_set_selected(s) ) cycle
                do j=1,sets(s)%ngeos
                    associate(g => sets(s)%geo(j))
                        if( .not. g%trg_ihess_loaded ) cycle
                        do i=1,sets(s)%top%nangles
                            if( err_item%OnlyFFOpt ) then
                                if( .not. sets(s)%top%angle_types(sets(s)%top%angles(i)%at)%ffoptactive ) cycle
                            end if
                            k1 = g%trg_ihess_angles(i)
                            k2 = g%ihess_angles(i)

                            diff = k2 - k1
                            w = g%weight
                            ihess_ase = ihess_ase + w * diff**2
                            totw = totw + w
                        end do
                    end associate
                end do
            end do

            if( totw .gt. 0.0d0 ) then
                err_item%RepValue = sqrt(ihess_ase / totw)
            end if
        case default
            call ffdev_utils_exit(DEV_ERR,1,'Unsupported realm in ffdev_err_ihess_error!')
    end select

end subroutine ffdev_err_ihess_error

! ==============================================================================
! subroutine ffdev_err_ihess_summary
! ==============================================================================

subroutine ffdev_err_ihess_summary(err_item,top,geo,printsum)

    use ffdev_topology
    use ffdev_geometry
    use ffdev_geometry_utils
    use ffdev_hessian_utils
    use ffdev_parameters_dat
    use ffdev_utils

    implicit none
    class(TypeEFTIHess) :: err_item
    type(TOPOLOGY)      :: top
    type(GEOMETRY)      :: geo
    logical             :: printsum
    ! --------------------------------------------------------------------------

    if( .not. err_item%PrintSummary .or. .not. geo%trg_ihess_loaded ) then
        printsum = .false.
        return
    end if

    select case(err_item%Realm)
        case(REALM_BOND_K)
            if( printsum .and. top%nbonds > 0 ) then
                call ffdev_hessian_print_trg_ihess_bonds(top,geo,err_item%OnlyFFOpt)
                if( err_item%Decomposition ) then
                    call ffdev_hessian_print_parts(top,geo,err_item%OnlyFFOpt,.false.)
                end if
            end if
            printsum = top%nbonds > 0
        case(REALM_ANGLE_K)
            if( printsum .and. top%nangles > 0 ) then
                call ffdev_hessian_print_trg_ihess_angles(top,geo,err_item%OnlyFFOpt)
                if( err_item%Decomposition ) then
                    call ffdev_hessian_print_parts(top,geo,err_item%OnlyFFOpt,.true.)
                end if
            end if
            printsum = top%nangles > 0
        case default
            call ffdev_utils_exit(DEV_ERR,1,'Unsupported realm in ffdev_err_ihess_summary!')
    end select

end subroutine ffdev_err_ihess_summary

! ------------------------------------------------------------------------------

end module ffdev_err_ihess
