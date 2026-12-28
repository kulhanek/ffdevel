! ==============================================================================
! This file is part of FFDevel.
!    Copyright (C) 2026 Petr Kulhanek, kulhanek@chemi.muni.cz
!    Copyright (C) 2019 Petr Kulhanek, kulhanek@chemi.muni.cz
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

module ffdev_err_dihedrals

use ffdev_constants
use ffdev_variables
use ffdev_errors_dat

!===============================================================================

type, extends(ErrorFceType) :: TypeEFTDihedrals
    contains
        ! executive methods
        procedure   :: set_title_errfce         => ffdev_err_dihedrals_set_title
        procedure   :: calc_errfce              => ffdev_err_dihedrals_error
        procedure   :: print_sia_summary_errfce => ffdev_err_dihedrals_sia
        procedure   :: print_individual_summary_errfce => ffdev_err_dihedrals_summary_targetset
        procedure   :: print_pts_summary_errfce => ffdev_err_dihedrals_summary
end type TypeEFTDihedrals

contains

!===============================================================================
! Subroutine:  ffdev_err_dihedrals_set_title
!===============================================================================

subroutine ffdev_err_dihedrals_set_title(err_item)

    implicit none
    class(TypeEFTDihedrals)    :: err_item
    ! --------------------------------------------------------------------------

    err_item%Title = 'Dihedrals'

end subroutine ffdev_err_dihedrals_set_title

! ==============================================================================
! subroutine ffdev_err_dihedrals_error
! ==============================================================================

subroutine ffdev_err_dihedrals_error(err_item)

    use ffdev_targetset_dat
    use ffdev_utils
    use ffdev_geometry
    use ffdev_errors_dat

    implicit none
    class(TypeEFTDihedrals) :: err_item
    ! --------------------------------------------
    integer             :: i,j,q,ai,aj,ak,al
    real(DEVDP)         :: err,seterrdihedrals,totw,w
    real(DEVDP)         :: d0,dt
    ! --------------------------------------------------------------------------

    err_item%RepValue = 0.0d0

    seterrdihedrals = 0.0
    totw = 0

    do i=1,nsets
        if( .not. err_item%is_set_selected(i) ) cycle
        do q=1,sets(i)%top%ndihedrals
            if( err_item%OnlyFFOpt ) then
                if( .not. sets(i)%top%dihedral_types(sets(i)%top%dihedrals(q)%dt)%ffoptactive ) cycle
            end if

            ai = sets(i)%top%dihedrals(q)%ai
            aj = sets(i)%top%dihedrals(q)%aj
            ak = sets(i)%top%dihedrals(q)%ak
            al = sets(i)%top%dihedrals(q)%al

            do j=1,sets(i)%ngeos
                w = err_item%get_pts_weight(i,j)
                if( w == 0.0d0 ) cycle
                if( (.not. sets(i)%geo(j)%trg_crd_optimized) .or. sets(i)%geo(j)%trg_crd_optfailed ) cycle

                d0 = ffdev_geometry_get_dihedral(sets(i)%geo(j)%crd,ai,aj,ak,al)
                dt = ffdev_geometry_get_dihedral(sets(i)%geo(j)%trg_crd,ai,aj,ak,al)

                err = ffdev_geometry_get_dihedral_deviation(d0,dt)  ! this needs values in RAD
                err = err * DEV_R2D

                seterrdihedrals = seterrdihedrals + w * err**2
                totw = totw + w
            end do
        end do
    end do

    if( totw .gt. 0 ) then
        err_item%RepValue = sqrt(seterrdihedrals/totw)
    end if

end subroutine ffdev_err_dihedrals_error

! ==============================================================================
! subroutine ffdev_err_dihedrals_sia
! ==============================================================================

subroutine ffdev_err_dihedrals_sia(err_item)

    use ffdev_err_geometry_sia

    implicit none
    class(TypeEFTDihedrals) :: err_item
    ! --------------------------------------------------------------------------

    call ffdev_err_geometry_sia_summary(err_item,SIA_DIHEDRALS)

end subroutine ffdev_err_dihedrals_sia


! ==============================================================================
! subroutine ffdev_err_dihedrals_summary_targetset
! ==============================================================================

subroutine ffdev_err_dihedrals_summary_targetset(err_item)

    use ffdev_geometry_utils

    implicit none
    class(TypeEFTDihedrals) :: err_item
    ! --------------------------------------------

    if( .not. err_item%PrintSummary ) return

    call ffdev_geometry_utils_targetset_stat_dihedrals(err_item%OnlyFFOpt)

end subroutine ffdev_err_dihedrals_summary_targetset

! ==============================================================================
! subroutine ffdev_err_dihedrals_summary
! ==============================================================================

subroutine ffdev_err_dihedrals_summary(err_item,top,geo,printsum)

    use ffdev_topology
    use ffdev_geometry
    use ffdev_geometry_utils

    implicit none
    class(TypeEFTDihedrals) :: err_item
    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo
    logical                 :: printsum
    ! --------------------------------------------------------------------------

    if( .not. err_item%PrintSummary ) return
    if( .not. geo%trg_crd_optimized ) return

    if( printsum .eqv. .false. ) then
        printsum = top%ndihedrals .gt. 0
        return
    end if

    call ffdev_geometry_utils_comp_dihedrals(.false.,top,geo%trg_crd,geo%crd,err_item%OnlyFFOpt)

end subroutine ffdev_err_dihedrals_summary

! ------------------------------------------------------------------------------

end module ffdev_err_dihedrals
