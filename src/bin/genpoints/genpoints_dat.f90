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
! WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
! FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with FFDevel. If not, see <http://www.gnu.org/licenses/>.
! ==============================================================================

module ffdev_genpoints_dat

use ffdev_sizes, only: DEVDP, MAX_PATH, MAX_CVTYPE

implicit none

! ------------------------------------------------------------------------------
! generator methods
integer, parameter     :: GENPOINTS_SYSTEMATIC_METHOD   = 0
integer, parameter     :: GENPOINTS_SOBOL_METHOD        = 1

character(len=16), parameter :: GENPOINTS_NAMES(0:1) = &
    [character(len=16) :: 'systematic', 'sobol']

! === [files] ==================================================================
character(len=MAX_PATH) :: GenTopName      ! input topology name (topology)
character(len=MAX_PATH) :: GenCrdName      ! input coordinate name (input)
character(len=MAX_PATH) :: GenOutName   = 'points.pts'      ! output name (output)
character(len=MAX_PATH) :: GenENEName   = 'points.ene'      ! energy name (energy)
character(len=MAX_PATH) :: GenFinName   = 'min.pts'         ! structure with global minimum energy (global)

! === [points] =================================================================
integer         :: GeneratorMethod      = GENPOINTS_SYSTEMATIC_METHOD   ! (method)
logical         :: PerturbSiblings      = .false.                       ! (siblings)
real(DEVDP)     :: BasePerturbation     = 20.0d0                        ! (basepert)
real(DEVDP)     :: RandomPerturbation   = 10.0d0                        ! (rndpert)
real(DEVDP)     :: MaxEnergy            = -1.0d0                        ! (maxene) negative disables filtering

! === [systematic] =============================================================
integer         :: NumOf1DPoints        = 18        ! (nsteps)
real(DEVDP)     :: StartValue           = -179.0    ! (start)

! === [sobol] ==================================================================
integer         :: NumOfBits            = 8         ! (nbits)
logical         :: Scramble             = .true.    ! (scramble)

! === [restraints] =============================================================

type GENRESTRAINT
    real(DEVDP)                 :: trg_value  ! angular targets in radians
    logical                     :: scan
    character(len=MAX_CVTYPE)   :: cvtype
    integer,allocatable         :: ai(:)
end type GENRESTRAINT

type(GENRESTRAINT),allocatable  :: InputRestraints(:)    ! input restraints

! examples:
! B VALUE AT1 AT2
! A VALUE AT1 AT2 AT3
! D VALUE AT1 AT2 AT3 AT4
! D SCAN  AT1 AT2 AT3 AT4        <- value will be filled from the CV scanner
! B and A do not support SCAN mode
! value can be a number or KEEP to use the value from the input geometry

! ------------------------------------------------------------------------------

type GENSIBLINGGROUP
    integer                 :: bond(2)
    integer, allocatable    :: dihedrals(:)
end type GENSIBLINGGROUP

type GENPOINT
    real(DEVDP),allocatable :: crd(:,:)         ! geometry (3,natoms)
    real(DEVDP)             :: energy
    real(DEVDP),allocatable :: dihedrals(:)     ! number of scanned CVs
    logical                 :: optimized
end type GENPOINT

integer                     :: NPoints      ! number of points
type(GENPOINT),allocatable  :: Points(:)    ! generated points

real(DEVDP)                 :: MinOptEnergy
integer                     :: MinOptEnergyPtsIndex    ! index to points

! ------------------------------------------------------------------------------

end module ffdev_genpoints_dat
