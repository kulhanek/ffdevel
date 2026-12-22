! ==============================================================================
! This file is part of FFDevel.
!    Copyright (C) 2020 Petr Kulhanek, kulhanek@chemi.muni.cz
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

module ffdev_geometry_dat

use ffdev_sizes

! ------------------------------------------------------------------------------

integer,parameter :: HC_BOND        = 1
integer,parameter :: HC_ANGLE       = 2
integer,parameter :: HC_DIH         = 3
integer,parameter :: HC_IMPROPER    = 4
integer,parameter :: HC_ELE14       = 5
integer,parameter :: HC_REP14       = 6
integer,parameter :: HC_DIS14       = 7
integer,parameter :: HC_ELE         = 8
integer,parameter :: HC_REP         = 9
integer,parameter :: HC_DIS         = 10
integer,parameter :: HC_SOLELE      = 11
integer,parameter :: HC_SOLNP       = 12
integer,parameter :: HC_COUNT = HC_SOLNP

character(8),parameter :: HC_LABEL(HC_COUNT) = [character(8) :: &
    'Bond','Angle','Dih','Improper','Ele14','Rep14','Dis14','Ele','Rep','Dis','SolEle','SolNP']

! ------------------------------------------------------------------------------

type RESTRAINT
    real(DEVDP)                 :: trg_value
    real(DEVDP)                 :: value
    character(len=MAX_CVTYPE)   :: cvtype
    integer,pointer             :: ai(:)
    ! RST driving
    real(DEVDP)                 :: start_value
    real(DEVDP)                 :: stop_value
end type RESTRAINT

! ------------------------------------------------------------------------------

type GEOMETRY
    integer                 :: id
    integer                 :: natoms           ! number of atoms
    character(len=MAX_PATH) :: name
    character(len=MAX_PATH) :: title
    real(DEVDP)             :: weight           ! contribution to all data
! geometry data
    integer,pointer         :: z(:)             ! proton numbers
    real(DEVDP),pointer     :: crd(:,:)         ! geometry (3,natoms)
! energies
    real(DEVDP)             :: bond_ene         ! bond energy
    real(DEVDP)             :: angle_ene        ! angle energy
    real(DEVDP)             :: dih_ene          ! dihedral energy
    real(DEVDP)             :: impropr_ene      ! improper energy
    real(DEVDP)             :: ele14_ene        ! 1-4 electrostatics
    real(DEVDP)             :: rep14_ene        ! 1-4 vdW - repulsion
    real(DEVDP)             :: dis14_ene        ! 1-4 vdW - dispersion
    real(DEVDP)             :: ele_ene          ! electrostatics
    real(DEVDP)             :: rep_ene          ! vdW - repulsion
    real(DEVDP)             :: dis_ene          ! vdW - dispersion
    real(DEVDP)             :: solel_ene        ! solvation energy - electrostatic contribution
    real(DEVDP)             :: solnp_ene        ! solvation energy - non-polar contribution
    real(DEVDP)             :: total_ene        ! total energy from MM

! derivatives, etc.
    real(DEVDP),pointer     :: grd(:,:)         ! physical MM gradient (3,natoms)
    real(DEVDP),pointer     :: hess(:,:,:,:)    ! hessian (3,natoms,3,natoms) or normal modes
    real(DEVDP),pointer     :: nmodes(:,:,:,:)  ! normal modes (3,natoms,3,natoms)
    real(DEVDP),pointer     :: freq(:)          ! frequencies of normal vibrations (3*natoms)
    real(DEVDP),allocatable :: ihess_parts(:,:) ! only during one point summary
    real(DEVDP),pointer     :: ihess_bonds(:)   ! hessian in internal coordinates - bonds
    real(DEVDP),pointer     :: ihess_angles(:)  ! hessian in internal coordinates - angles

! target data
    logical                 :: exact_constraints = .false.  ! last successful AL result
    character(96)           :: constraint_failure = ''
    logical                 :: trg_crd_optimized    ! indicates that the geometry was MM optimized
    logical                 :: trg_crd_optfailed    ! indicates that the geometry optimization failed
    logical                 :: trg_ene_loaded
    logical                 :: trg_crd_loaded
    logical                 :: trg_grd_loaded
    logical                 :: trg_hess_loaded
    logical                 :: trg_ihess_loaded
    logical                 :: trg_freq_loaded
    logical                 :: trg_esp_loaded
    real(DEVDP)             :: trg_energy           ! target energy
    real(DEVDP),pointer     :: trg_crd(:,:)         ! target geometry (3,natoms)
    real(DEVDP),pointer     :: trg_grd(:,:)         ! target gradient (3,natoms)
    real(DEVDP),pointer     :: trg_cv_ijac(:,:) => null() ! pseudoinverse of target CV derivatives
    real(DEVDP),pointer     :: trg_cv_grad(:) => null() ! target generalized gradients
    real(DEVDP),pointer     :: trg_hess(:,:,:,:)    ! target hessian (3,natoms,3,natoms)
    real(DEVDP),pointer     :: trg_ihess_bonds(:)   ! target hessian in internal coordinates - bonds
    real(DEVDP),pointer     :: trg_ihess_angles(:)  ! target hessian in internal coordinates - angles
    real(DEVDP),pointer     :: trg_nmodes(:,:,:,:)  ! target normal modes (3,natoms,3,natoms)
    real(DEVDP),pointer     :: trg_freq(:)          ! target frequencies (3*natoms)
    integer                 :: esp_npoints          ! number of ESP points
    real(DEVDP),pointer     :: trg_esp(:,:)         ! target ESP (4,npoints)
! restraints
    integer                 :: nrst                 ! number of restraints
    type(RESTRAINT),pointer :: rst(:)               ! restraints
    real(DEVDP),pointer     :: rst_grd(:,:) => null() ! restraint gradient (3,natoms)
    real(DEVDP)             :: rst_energy           ! colvar energy penalty
! supplemental data
    logical                 :: sup_chrg_loaded
    real(DEVDP),pointer     :: sup_chrg(:)          ! partial atomic charges
end type GEOMETRY

! ------------------------------------------------------------------------------
! force constants for collective variables

real(DEVDP)     :: DIS_FC   = 1000.0     ! kcal/mol/A^2
real(DEVDP)     :: ANG_FC   = 1000.0     ! kcal/mol/rad^2

! which energy should be loaded
character(len=MAX_PATH) :: LoadEnergy   = ''

! which charges should be loaded
character(len=MAX_PATH) :: LoadCharges  = ''

! ------------------------------------------------------------------------------

integer,parameter   :: GEO_INFO_ABSENERGY = 1
integer,parameter   :: GEO_INFO_RELENERGY = 2
integer,parameter   :: GEO_INFO_NOENERGY  = 3

! ------------------------------------------------------------------------------

end module ffdev_geometry_dat
