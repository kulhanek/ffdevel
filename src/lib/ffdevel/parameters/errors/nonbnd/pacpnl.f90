! ==============================================================================
! This file is part of FFDevel.
!    Copyright (C) 2020 Petr Kulhanek, kulhanek@chemi.muni.cz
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

module ffdev_err_pacpnl

use ffdev_constants
use ffdev_variables

use ffdev_errors_dat

implicit none
private
public :: TypeEFTPACPnl

type, extends(ErrorFceType) :: TypeEFTPACPnl
    real(DEVDP) :: Temperature
    contains
        procedure :: init_errfce                     => ffdev_err_pacpnl_init
        procedure :: load_errfce                     => ffdev_err_pacpnl_ctrl
        procedure :: set_title_errfce                => ffdev_err_pacpnl_set_title
        procedure :: calc_errfce                     => ffdev_err_pacpnl_error
        procedure :: print_individual_summary_errfce => ffdev_err_pacpnl_summary
        procedure :: print_pts_summary_errfce        => ffdev_err_pacpnl_pts
end type TypeEFTPACPnl

contains

subroutine ffdev_err_pacpnl_init(err_item)
    class(TypeEFTPACPnl) :: err_item

    call err_item%ErrorFceType%init_errfce()
    err_item%Temperature = 0.0d0
end subroutine ffdev_err_pacpnl_init

! ------------------------------------------------------------------------------

subroutine ffdev_err_pacpnl_ctrl(err_item,fin)
    use prmfile

    class(TypeEFTPACPnl) :: err_item
    type(PRMFILE_TYPE)   :: fin

    call err_item%ErrorFceType%load_errfce(fin)
    if( prmfile_get_real8_by_key(fin,'temp',err_item%Temperature) ) then
        write(DEV_OUT,140) err_item%Temperature
    else
        write(DEV_OUT,145) err_item%Temperature
    end if

140 format('Boltzmann weighting per mol (temp)     = ',f21.8)
145 format('Boltzmann weighting per mol (temp)     = ',f21.8,'         (default)')
end subroutine ffdev_err_pacpnl_ctrl

! ------------------------------------------------------------------------------

subroutine ffdev_err_pacpnl_set_title(err_item)
    class(TypeEFTPACPnl) :: err_item

    err_item%Title = 'pacpnl'
end subroutine ffdev_err_pacpnl_set_title

! ------------------------------------------------------------------------------

subroutine ffdev_err_pacpnl_error(err_item)
    class(TypeEFTPACPnl) :: err_item

    call evaluate_pacpnl(err_item,.false.)
end subroutine ffdev_err_pacpnl_error

! ------------------------------------------------------------------------------

subroutine ffdev_err_pacpnl_summary(err_item)
    class(TypeEFTPACPnl) :: err_item

    if( .not. err_item%PrintSummary ) return
    call evaluate_pacpnl(err_item,.true.)
end subroutine ffdev_err_pacpnl_summary

! ------------------------------------------------------------------------------

subroutine evaluate_pacpnl(err_item,print_rows)
    use ffdev_targetset_dat, only: sets, nsets

    class(TypeEFTPACPnl) :: err_item
    logical, intent(in)  :: print_rows
    integer              :: i,j,k
    real(DEVDP)          :: diff,pnl,w,tote,totw

    if( print_rows ) then
        write(DEV_OUT,*)
        write(DEV_OUT,5)
        write(DEV_OUT,110)
        write(DEV_OUT,120)
    end if

    ! Average the RMS charge differences per geometry, giving each molecule
    ! equal weight unless a Boltzmann temperature and target energy are available.
    tote = 0.0d0
    totw = 0.0d0
    do i=1,nsets
        if( .not. err_item%is_set_selected(i) ) cycle
        if( sets(i)%top%natoms <= 0 ) cycle
        do j=1,sets(i)%ngeos
            associate(top => sets(i)%top, geo => sets(i)%geo(j))
                if( .not. geo%sup_chrg_loaded ) cycle
                w = 1.0d0
                if( err_item%Temperature > 0.0d0 .and. geo%trg_ene_loaded ) then
                    w = exp(-geo%trg_energy/(err_item%Temperature*DEV_Rgas))
                end if
                pnl = 0.0d0
                do k=1,top%natoms
                    diff = top%atoms(k)%charge - geo%sup_chrg(k)
                    pnl = pnl + diff**2
                end do
                pnl = sqrt(pnl/real(top%natoms,DEVDP))
                tote = tote + w*pnl
                totw = totw + w
                if( print_rows ) write(DEV_OUT,130) i,j,w,pnl
            end associate
        end do
    end do

    err_item%RepValue = 0.0d0
    if( totw > 0.0d0 ) err_item%RepValue = tote/totw
    if( print_rows ) then
        write(DEV_OUT,120)
        write(DEV_OUT,140) err_item%RepValue
    end if

  5 format('# Partial Atomic Charge Penalties')
110 format('# SET  GeoID Weight    Penalty')
120 format('# --- ------ ------ ----------')
130 format(I5,1X,I6,1X,F6.4,1X,F10.4)
140 format('# Final error (weighted per geometry) =  ',F10.3)
end subroutine evaluate_pacpnl

! ------------------------------------------------------------------------------

subroutine ffdev_err_pacpnl_pts(err_item,top,geo,printsum)
    use ffdev_topology_dat, only: TOPOLOGY
    use ffdev_geometry_dat, only: GEOMETRY

    class(TypeEFTPACPnl) :: err_item
    type(TOPOLOGY)       :: top
    type(GEOMETRY)       :: geo
    logical              :: printsum
    integer              :: k
    real(DEVDP)          :: diff,minv,maxv

    if( .not. err_item%PrintSummary ) return
    if( .not. geo%sup_chrg_loaded .or. top%natoms <= 0 ) return
    if( .not. printsum ) then
        printsum = .true.
        return
    end if

    write(DEV_OUT,*)
    write(DEV_OUT,10)
    write(DEV_OUT,20)
    minv = huge(minv)
    maxv = -huge(maxv)
    do k=1,top%natoms
        associate(atom => top%atoms(k))
            diff = geo%sup_chrg(k) - atom%charge
            write(DEV_OUT,30) k,atom%name,top%atom_types(atom%typeid)%name,atom%symmclass, &
                              atom%charge,geo%sup_chrg(k),diff
            minv = min(minv,diff)
            maxv = max(maxv,diff)
        end associate
    end do
    write(DEV_OUT,20)
    write(DEV_OUT,60) minv
    write(DEV_OUT,70) maxv

 10 format('# Atom  Name  Type SymmClass  TopCharge  GeoCharge Difference')
 20 format('# ---- ------ ---- --------- ---------- ---------- ----------')
 30 format(I6,1X,A6,1X,A4,1X,I9,1X,F10.4,1X,F10.4,1X,F10.4)
 60 format('# Min difference       =                           ',F10.4)
 70 format('# Max difference       =                           ',F10.4)

end subroutine ffdev_err_pacpnl_pts

end module ffdev_err_pacpnl
