! ==============================================================================
! This file is part of FFDevel.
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

module ffdev_topology_dat

use ffdev_sizes
use ffdev_constants
use ffdev_variables

! ------------------------------------------------------------------------------

type ATOM
    real(DEVDP)             :: charge
    character(MAX_TNAME)    :: name
    integer                 :: residx
    character(MAX_RNAME)    :: resname
    integer                 :: typeid
    integer                 :: nbonds
    integer,pointer         :: bonded(:)
    integer                 :: frgid            ! fragment ID for NB error function
    integer                 :: symmclass
    logical                 :: ffoptactive      ! this type is subject of ffopt
    integer                 :: chrg_prm_id = 0 ! global parameter index, zero if dependent or fixed
    integer                 :: charge_group = 0 ! first atom of charge-constrained molecule
end type ATOM

! ------------------------------------------------------------------------------

type BOND
    integer ::  ai,aj   ! bonded atoms
    integer ::  bt      ! bond type
end type BOND

! ------------------------------------------------------------------------------

! prm_* indices refer to params(:), with zero denoting an unmapped parameter.
type BOND_TYPE
    integer     :: ti, tj   ! atom types
    integer     :: model    ! bond model type
    real(DEVDP) :: d0       ! equilibrium distance
    real(DEVDP) :: k        ! force constant
    logical     :: ffoptactive      ! this type is subject of ffopt
    integer :: prm_d0 = 0, prm_k = 0
end type BOND_TYPE

! ------------------------------------------------------------------------------

type ANGLE
    integer ::  ai,aj,ak    ! bonded atoms
    integer ::  at          ! angle type
end type ANGLE

! ------------------------------------------------------------------------------

type ANGLE_TYPE
    integer     :: ti, tj, tk   ! atom types
    integer     :: model        ! angle model type
    real(DEVDP) :: a0           ! equilibrium angle
    real(DEVDP) :: k            ! force constant
    logical     :: ffoptactive      ! this type is subject of ffopt
    integer :: prm_a0 = 0, prm_k = 0
end type ANGLE_TYPE

! ------------------------------------------------------------------------------

type DIHEDRAL
    integer ::  ai,aj,ak,al ! bonded atoms
    integer ::  dt          ! dihedral type
end type DIHEDRAL

! ------------------------------------------------------------------------------

type DIHEDRAL_TYPE
    integer             :: ti, tj, tk, tl   ! atom types
    integer             :: n                ! sequence size
    real(DEVDP)         :: inv_scee         ! 1 / 1-4 electrostatics scaling factor
    real(DEVDP)         :: inv_scnb         ! 1 / 1-4 NB scaling factor
    integer             :: mode             ! dihedral mode, 1 - cos, 2 - grbf
    real(DEVDP),pointer :: v(:)             ! cos - energies
    real(DEVDP),pointer :: g(:)             ! cos - phases
    real(DEVDP),pointer :: c(:)             ! grbf - weights
    real(DEVDP),pointer :: p(:)             ! grbf - positions
    real(DEVDP),pointer :: w2(:)            ! grbf - widths
    logical,pointer     :: enabled(:)       ! what is enabled, applicable both to cos and grbf
    logical             :: ffoptactive      ! this type is subject of ffopt
    integer :: prm_scee = 0, prm_scnb = 0
    integer,allocatable :: prm_v(:), prm_g(:), prm_c(:)
end type DIHEDRAL_TYPE

integer,parameter       :: DIH_COS      = 1
integer,parameter       :: DIH_GRBF     = 2

! ------------------------------------------------------------------------------

type IMPROPER_TYPE
    integer     :: ti, tj, tk, tl   ! atom types
    real(DEVDP) :: v
    real(DEVDP) :: g
    logical     :: ffoptactive      ! this type is subject of ffopt
    integer :: prm_v = 0, prm_g = 0
end type IMPROPER_TYPE

! ------------------------------------------------------------------------------

type NB_PAIR
    integer     ::  ai,aj       ! pair
    integer     ::  nbt         ! NB type
    integer     ::  nbtii,nbtjj ! NB types of corresponding like atoms
    integer     ::  dt          ! dihedral type for scaling factors
    ! acceleration data -  do not use for regular use
    ! these data are updated when nb_params_update .eqv. .true.      !
        real(DEVDP) ::  pa1
        real(DEVDP) ::  c6
        real(DEVDP) ::  q1,q2
end type NB_PAIR

! ------------------------------------------------------------------------------

type NB_PAIR_ENERGY
        real(DEVDP) :: tot_ene
        real(DEVDP) :: ele_ene
        real(DEVDP) :: rep_ene
        real(DEVDP) :: dis_ene
end type NB_PAIR_ENERGY

! ------------------------------------------------------------------------------

type ATOM_TYPE
    character(MAX_TNAME)    :: name
    real(DEVDP)             :: mass
    integer                 :: z
    integer                 :: glbtypeid        ! global type id
    logical                 :: ffoptactive      ! this type is subject of ffopt
    ! NB parameters
    real(DEVDP)             :: PA
    real(DEVDP)             :: PB
    real(DEVDP)             :: RC               ! BJ damping radius
end type ATOM_TYPE

! ------------------------------------------------------------------------------

type NB_TYPE
    integer             :: ti,tj                ! atom types
    real(DEVDP)         :: eps, r0              ! LJ parameters
    logical             :: ffoptactive          ! this type is subject of ffopt
    integer             :: nbii, nbjj           ! links to like nb_types
    integer :: prm_eps = 0, prm_r0 = 0
end type NB_TYPE

! ------------------------------------------------------------------------------

type TOPOLOGY
! general info
    character(len=255)          :: name
    integer                     :: natoms
    type(ATOM),pointer          :: atoms(:)

! bonded terms
    integer                     :: nbonds
    type(BOND),pointer          :: bonds(:)
    integer                     :: nbond_types
    type(BOND_TYPE),pointer     :: bond_types(:)

    integer                     :: nangles
    type(ANGLE),pointer         :: angles(:)
    integer                     :: nangle_types
    type(ANGLE_TYPE),pointer    :: angle_types(:)

    integer                     :: ndihedrals
    type(DIHEDRAL),pointer      :: dihedrals(:)
    integer                     :: ndihedral_types
    integer                     :: ndihedral_seq_size
    type(DIHEDRAL_TYPE),pointer :: dihedral_types(:)

    integer                     :: nimpropers
    type(DIHEDRAL),pointer      :: impropers(:)
    integer                     :: nimproper_types
    type(IMPROPER_TYPE),pointer :: improper_types(:)

! non-bonded terms
    integer                     :: nb_size
    type(NB_PAIR),pointer       :: nb_list(:)
    integer                     :: natom_types
    type(ATOM_TYPE),pointer     :: atom_types(:)
    integer                     :: nnb_types
    type(NB_TYPE),pointer       :: nb_types(:)
    integer                     :: nfragments
    integer                     :: nsymm_classes
    integer                     :: total_charge
    ! this update  nb parameters
    logical                     :: nb_params_update

! solvent   
    integer                     :: solvent_id
    integer :: prm_glb_scee = 0, prm_glb_scnb = 0
end type TOPOLOGY

! ------------------------------------------------------------------------------
! global options in

logical     :: dih_cos_only     = .false.       ! .true. -> SUM Vn*cos(n*phi-gamma)
                                                ! .false. -> SUM Vn*(1+cos(n*phi-gamma))

! ==============================================================================
! ==== electrostatics
! ==============================================================================

real(DEVDP) :: ele_qscale                   = 1.0d0     ! scaling factor for charges
real(DEVDP) :: glb_iscee                    = 1.0d0     ! global scaling for 1-4 electrostatics

! ==============================================================================
! ==== vdW modes
! ==============================================================================

! ####################################################################

! combining rules - applicable for NB_MODE_LJ
integer,parameter   :: LJ_COMB_RULE_LB      = 11        ! LB (Lorentz-Berthelot)
integer,parameter   :: LJ_COMB_RULE_WH      = 12        ! WH (Waldman-Hagler)
integer,parameter   :: LJ_COMB_RULE_KG      = 13        ! KG (Kong)
integer,parameter   :: LJ_COMB_RULE_FH      = 14        ! FB (Fender-Halsey)

! ==============================================================================
! nb_mode
integer,parameter   :: NB_VDW_LJ            = 13        ! Lenard-Jones

! employed method for NB interactions
integer     :: nb_mode                      = NB_VDW_LJ

! LJ
integer     :: lj_comb_rules                = LJ_COMB_RULE_LB

! RUNTIME setup
logical     :: ApplyCombiningRules          = .false.       ! apply combination rules in every error evaluation
! ------------------------------------------------------------------------------

real(DEVDP) :: glb_iscnb                    = 1.0d0         ! global scaling for 1-4 NB interactions

! ------------------------------------------------------------------------------

end module ffdev_topology_dat
