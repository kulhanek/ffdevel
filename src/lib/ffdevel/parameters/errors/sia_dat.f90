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

module ffdev_sia_dat

use ffdev_constants, only: DEVDP

! ------------------------------------------------------------------------------

implicit none
private
public :: SIA_TYPE, SIA_BLOCK, SIA_SPECTRUM, SIA_GAIN

character(*),parameter,public :: SIA_HEADER = '#   ID ST   Iden Realm         TI   TJ   TK   TL  PN'
character(*),parameter,public :: SIA_RULE   = '# ---- -- ------ ----------- ---- ---- ---- ---- ---'
real(DEVDP),parameter,public :: SIA_WEAK_RATIO = 1.0d-3

! ------------------------------------------------------------------------------

type SIA_BLOCK
    character(32)               :: source = ''
    integer,allocatable         :: mask(:,:)    ! set, geometry and component by observation
    logical                     :: relaxed = .false.
    ! Accept either raw sensitivity rows or their compact equivalent diag(sigma)*V^T.
    real(DEVDP),allocatable     :: rows(:,:)
    integer,allocatable         :: ids(:)
    character(len(SIA_HEADER)),allocatable :: labels(:)
    integer                     :: nobs = 0
    logical                     :: numerical = .false.
    character(80)               :: name = ''
    real(DEVDP)                 :: weight = 1.0d0
    ! Penalty denominator, applied only when forming the normalized objective.
    real(DEVDP)                 :: normalizer = 1.0d0
end type

! ------------------------------------------------------------------------------

type SIA_SPECTRUM
    real(DEVDP),allocatable     :: sigma(:)
    real(DEVDP),allocatable     :: vt(:,:)
    real(DEVDP),allocatable     :: sd(:)
    real(DEVDP)                 :: tol = 0.0d0
    integer                     :: rank = 0
end type

! ------------------------------------------------------------------------------

type SIA_GAIN
    integer                     :: rank_gain
    integer                     :: base_rank
    real(DEVDP)                 :: base_condition
    real(DEVDP)                 :: emin_gain
    ! Negative values denote undefined metrics or unbounded uncertainties.
    real(DEVDP)                 :: logdet
    real(DEVDP)                 :: weakest
    real(DEVDP)                 :: complement
    real(DEVDP)                 :: redundancy
    real(DEVDP),allocatable     :: reduction(:)
end type

! ------------------------------------------------------------------------------

type SIA_TYPE
    logical                     :: relaxed = .false.
    integer                     :: nrows = 0
    integer,allocatable         :: ids(:)
    integer,allocatable         :: column(:)
    integer,allocatable         :: source(:,:)
    real(DEVDP),allocatable     :: jac(:,:)
    logical                     :: negative_weight = .false.
    logical                     :: numerical = .false.
end type

! ------------------------------------------------------------------------------

! Allocate lazily and release at the end of each SIA report.
type SIA_RESPONSE
    real(DEVDP),allocatable     :: dxdp(:,:)
    integer                     :: info = 0
end type SIA_RESPONSE

! ------------------------------------------------------------------------------

type SIA_SET
    type(SIA_RESPONSE),allocatable :: geo(:)
end type SIA_SET

! ------------------------------------------------------------------------------

type(SIA_SET),allocatable,public :: sia_cache(:)

! ------------------------------------------------------------------------------

end module ffdev_sia_dat
