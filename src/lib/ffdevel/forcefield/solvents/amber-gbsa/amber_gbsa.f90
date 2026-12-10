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

module ffdev_amber_gbsa

use ffdev_constants
use ffdev_variables
use ffdev_topology_dat
use ffdev_solvents_dat

! ------------------------------------------------------------------------------

private :: evaluate_igb5, evaluate_gbsa1, screened_integral

! igb = 5 parameters

! AMBER LEaP mbondi2 radii (angstroms) and dimensionless screening factors.
! Indexed by atomic number. Entry 0 is the LEaP fallback for other elements.
real(DEVDP), private, parameter :: mbondi2_radius(0:17) = [ &
    1.50d0, 1.20d0, 1.50d0, 1.50d0, 1.50d0, 1.50d0, 1.70d0, 1.55d0, 1.50d0, &
    1.50d0, 1.50d0, 1.50d0, 1.50d0, 1.50d0, 2.10d0, 1.85d0, 1.80d0, 1.70d0 ]
real(DEVDP), private, parameter :: mbondi2_screen(0:17) = [ &
    0.80d0, 0.85d0, 0.80d0, 0.80d0, 0.80d0, 0.80d0, 0.72d0, 0.79d0, 0.85d0, &
    0.88d0, 0.80d0, 0.80d0, 0.80d0, 0.80d0, 0.80d0, 0.86d0, 0.96d0, 0.80d0 ]
real(DEVDP), private, parameter :: mbondi2_nh_radius = 1.30d0
real(DEVDP), private, parameter :: mbondi2_ua_radius = 2.20d0
character(2), private, parameter :: ua_types(3) = ['C1', 'C2', 'C3']
real(DEVDP), private, parameter :: ua_min_mass(3) = [13.0d0, 14.0d0, 15.0d0]

real(DEVDP), private, parameter :: igb5_offset = 0.09d0
real(DEVDP), private, parameter :: igb5_alpha = 1.0d0, igb5_beta = 0.8d0, igb5_gamma = 4.85d0
real(DEVDP), private, parameter :: igb5_alpb_alpha = 0.571412d0
real(DEVDP), private, parameter :: igb5_coulomb = 332.05221729d0 ! kcal/mol, angstroms, elementary charges

! ------------------------------------------------------------------------------

! gbsa = 1 parameters

real(DEVDP), private, parameter :: lcpo_probe = 1.4d0

! AMBER sander LCPO coefficients (P1 through P4), indexed by heavy-atom bond count.
real(DEVDP), private, parameter :: lcpo_carbon_sp3(4,4) = reshape([ &
    0.77887d0, -0.28063d0,  -0.0012968d0,  0.00039328d0, &
    0.56482d0, -0.19608d0,  -0.0010219d0,  0.0002658d0, &
    0.23348d0, -0.072627d0, -0.00020079d0, 0.00007967d0, &
    0.0d0,      0.0d0,       0.0d0,        0.0d0 ], [4,4])
real(DEVDP), private, parameter :: lcpo_carbon_sp2(4,2:3) = reshape([ &
    0.51245d0,  -0.15966d0,  -0.00019781d0,  0.00016392d0, &
    0.070344d0, -0.019015d0, -0.000022009d0, 0.000016875d0 ], [4,2])
real(DEVDP), private, parameter :: lcpo_oxygen(4,2) = reshape([ &
    0.77914d0, -0.25262d0, -0.0016056d0,  0.00035071d0, &
    0.49392d0, -0.16038d0, -0.00015512d0, 0.00016453d0 ], [4,2])
real(DEVDP), private, parameter :: lcpo_oxygen_o(4) = [0.68563d0, -0.1868d0, -0.00135573d0, 0.00023743d0]
real(DEVDP), private, parameter :: lcpo_oxygen_o2(4) = [0.88857d0, -0.33421d0, -0.0018683d0, 0.00049372d0]
real(DEVDP), private, parameter :: lcpo_nitrogen(4,3) = reshape([ &
    0.73511d0,  -0.22116d0,  -0.00089148d0,  0.0002523d0, &
    0.41102d0,  -0.12254d0,  -0.000075448d0, 0.00011804d0, &
    0.062577d0, -0.017874d0, -0.00008312d0,  0.000019849d0 ], [4,3])
real(DEVDP), private, parameter :: lcpo_nitrogen_n3(4,3) = reshape([ &
    0.078602d0, -0.29198d0,  -0.0006537d0,  0.00036247d0, &
    0.22599d0,  -0.036648d0, -0.0012297d0,  0.000080038d0, &
    0.051481d0, -0.012603d0, -0.00032006d0, 0.000024774d0 ], [4,3])
real(DEVDP), private, parameter :: lcpo_sulfur(4) = [0.54581d0, -0.19477d0, -0.0012873d0, 0.00029247d0]
real(DEVDP), private, parameter :: lcpo_sulfur_sh(4) = [0.7722d0, -0.26393d0, 0.0010629d0, 0.0002179d0]
real(DEVDP), private, parameter :: lcpo_phosphorus(4,3:4) = reshape([ &
    0.3865d0,  -0.18249d0,   -0.0036598d0,  0.0004264d0, &
    0.03873d0, -0.0089339d0,  0.0000083582d0, 0.0000030381d0 ], [4,2])

! ------------------------------------------------------------------------------

type, extends(SolventType) :: AMBERGBSAType

! polar part
    integer     :: igb          ! only igb=5
    real(DEVDP) :: intdiel
    real(DEVDP) :: extdiel
    real(DEVDP) :: saltcon

    logical     :: alpb
    real(DEVDP) :: arad

! non-polar part
    integer     :: gbsa         ! only 0 (no gbsa), and 1 (LCPO model) 
    real(DEVDP) :: surften

    contains
        ! executive methods
        procedure           :: init_solvene             => ffdev_amber_gbsa_init
        procedure           :: load_solvene             => ffdev_amber_gbsa_load
        procedure           :: calc_solvene_energy      => ffdev_amber_gbsa_calc_energy
        procedure           :: calc_solvene_gradient    => ffdev_amber_gbsa_calc_gradient
end type AMBERGBSAType

contains
!===============================================================================
! Subroutine:  ffdev_amber_gbsa_init
!===============================================================================

subroutine ffdev_amber_gbsa_init(mysol)

    implicit none
    class(AMBERGBSAType)    :: mysol
    ! --------------------------------------------------------------------------

    call mysol%SolventType%init_solvene()

    mysol%igb       = 5
    mysol%intdiel   = 1.0d0
    mysol%extdiel   = 78.5d0
    mysol%saltcon   = 0.0d0

    mysol%alpb      = .false.
    mysol%arad      = 0.0d0

    mysol%gbsa      = 0
    mysol%surften   = 0.005d0

end subroutine ffdev_amber_gbsa_init

!===============================================================================
! Subroutine:  ffdev_amber_gbsa_load
!===============================================================================

subroutine ffdev_amber_gbsa_load(mysol,fin)

    use prmfile
    use ffdev_utils

    implicit none
    class(AMBERGBSAType)    :: mysol
    type(PRMFILE_TYPE)      :: fin
    ! --------------------------------------------------------------------------

    call mysol%SolventType%load_solvene(fin)

    if( prmfile_get_integer_by_key(fin,'igb', mysol%igb)) then
        write(DEV_OUT,100) mysol%igb
    else
        write(DEV_OUT,105) mysol%igb
    end if

    if( mysol%igb .ne. 5 ) then
        call ffdev_utils_exit(DEV_ERR,1,'igb can be only: 5!')
    end if

    if( prmfile_get_real8_by_key(fin,'intdiel', mysol%intdiel)) then
        write(DEV_OUT,110) mysol%intdiel
    else
        write(DEV_OUT,115) mysol%intdiel
    end if
    
    if( prmfile_get_real8_by_key(fin,'extdiel', mysol%extdiel)) then
        write(DEV_OUT,120) mysol%extdiel
    else
        write(DEV_OUT,125) mysol%extdiel
    end if

    if( mysol%extdiel .lt. 1.0d0  ) then
        call ffdev_utils_exit(DEV_ERR,1,'extdiel >= 1.0')
    end if

    if( (mysol%intdiel .lt. 1.0d0) .or. (mysol%intdiel .gt. mysol%extdiel)  ) then
        call ffdev_utils_exit(DEV_ERR,1,'(intdiel >= 1.0) && (intdiel <= extdiel)')
    end if

    if( prmfile_get_real8_by_key(fin,'saltcon', mysol%saltcon)) then
        write(DEV_OUT,130) mysol%saltcon
    else
        write(DEV_OUT,135) mysol%saltcon
    end if

    if( mysol%saltcon .lt. 0.0d0  ) then
        call ffdev_utils_exit(DEV_ERR,1,'saltcon >= 0.0')
    end if

! ----------------------------

    if( prmfile_get_logical_by_key(fin,'alpb', mysol%alpb)) then
        write(DEV_OUT,200) prmfile_onoff(mysol%alpb)
    else
        write(DEV_OUT,205) prmfile_onoff(mysol%alpb)
    end if

    if( prmfile_get_real8_by_key(fin,'arad', mysol%arad)) then
        write(DEV_OUT,210) mysol%arad
    else
        write(DEV_OUT,215) mysol%arad
    end if

    if( mysol%arad .lt. 0.0d0  ) then
        call ffdev_utils_exit(DEV_ERR,1,'arad >= 0.0')
    end if

! ----------------------------

    if( prmfile_get_integer_by_key(fin,'gbsa', mysol%gbsa)) then
        write(DEV_OUT,300) mysol%gbsa
    else
        write(DEV_OUT,305) mysol%gbsa
    end if

    if( mysol%gbsa .ne. 0 .and. mysol%gbsa .ne. 1 ) then
        call ffdev_utils_exit(DEV_ERR,1,'gbsa can be only: 0 and 1!')
    end if

    if( prmfile_get_real8_by_key(fin,'surften', mysol%surften)) then
        write(DEV_OUT,310) mysol%surften
    else
        write(DEV_OUT,315) mysol%surften
    end if

    if( mysol%surften .lt. 0.0d0  ) then
        call ffdev_utils_exit(DEV_ERR,1,'surften >= 0.0')
    end if

100  format ('igb                                    = ',i12)
105  format ('igb                                    = ',i12,'                  (default)')
110  format ('intdiel                                = ',f21.8)
115  format ('intdiel                                = ',f21.8,'         (default)')
120  format ('extdiel                                = ',f21.8)
125  format ('extdiel                                = ',f21.8,'         (default)')
130  format ('saltcon                                = ',f21.8)
135  format ('saltcon                                = ',f21.8,'         (default)')

200  format ('alpb                                   = ',a12)
205  format ('alpb                                   = ',a12,'                  (default)')
210  format ('arad                                   = ',f21.8)
215  format ('arad                                   = ',f21.8,'         (default)')

300  format ('gbsa                                   = ',i12)
305  format ('gbsa                                   = ',i12,'                  (default)')
310  format ('surften                                = ',f21.8)
315  format ('surften                                = ',f21.8,'         (default)')

end subroutine ffdev_amber_gbsa_load

!===============================================================================
! Subroutine: evaluate_igb5
!===============================================================================

subroutine evaluate_igb5(mysol,top,geo,gradient)

    use ffdev_topology_dat
    use ffdev_geometry_dat

    implicit none
    class(AMBERGBSAType)    :: mysol
    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo
    logical, intent(in)     :: gradient
    ! --------------------------------------------
    real(DEVDP)             :: radius(top%natoms), intrinsic(top%natoms), screened(top%natoms)
    real(DEVDP)             :: born(top%natoms), charge(top%natoms)
    real(DEVDP)             :: r, r2, integral, contribution, psi, tanh_psi
    real(DEVDP)             :: born_integral(top%natoms), denergy_dborn(top%natoms)
    real(DEVDP)             :: screened_dielectric, overlap, exponent, charge_product, denergy_dfgb
    real(DEVDP)             :: denergy_dshift, dintegral_dr, denergy_dproduct, pair_gradient(3)
    real(DEVDP)             :: kappa, inv_intdiel, inv_extdiel, dielectric, fgb, born_product, energy
    real(DEVDP)             :: arad, alpb_factor, alpb_shift
    real(DEVDP)             :: weights(top%natoms), total_weight, center(3), displacement(3)
    real(DEVDP)             :: inertia(3,3), determinant
    real(DEVDP)             :: cofactor(3,3), trace_cofactor
    logical                 :: geometric_arad
    integer                 :: i, j, k, z, ti, axis, row, col, row2, row3, col2, col3
    ! --------------------------------------------------------------------------

    do i=1,top%natoms
        ti = top%atoms(i)%typeid
        z = top%atom_types(ti)%z
        if( z < 1 .or. z > ubound(mbondi2_radius,1) ) z = 0
        radius(i) = mbondi2_radius(z)

        ! LEaP uses the first bonded neighbor for the hydrogen radius.
        if( z == 1 .and. top%atoms(i)%nbonds > 0 ) then
            j = top%atoms(i)%bonded(1)
            if( top%atom_types(top%atoms(j)%typeid)%z == 7 ) radius(i) = mbondi2_nh_radius
        else if( z == 6 ) then
            do k=1,size(ua_types)
                if( top%atom_types(ti)%name(1:2) == ua_types(k) .and. &
                    top%atom_types(ti)%mass >= ua_min_mass(k) ) radius(i) = mbondi2_ua_radius
            end do
        end if

        intrinsic(i) = radius(i) - igb5_offset
        screened(i) = mbondi2_screen(z) * intrinsic(i)
        charge(i) = ele_qscale * top%atoms(i)%charge
    end do

    ! Integrate each neighbor's screened sphere outside atom i's intrinsic sphere.
    do i=1,top%natoms
        integral = 0.0d0
        do j=1,top%natoms
            if( i == j ) cycle
            r = sqrt(sum((geo%crd(:,i) - geo%crd(:,j))**2))
            call screened_integral(intrinsic(i),screened(j),r,contribution)
            integral = integral + contribution
        end do

        psi = intrinsic(i) * integral
        tanh_psi = tanh(igb5_alpha*psi - igb5_beta*psi**2 + igb5_gamma*psi**3)
        born(i) = 1.0d0 / (1.0d0/intrinsic(i) - tanh_psi/radius(i))
        if( gradient ) then
            born_integral(i) = born(i)**2 * (1.0d0 - tanh_psi**2) * intrinsic(i)/radius(i) * &
                               (igb5_alpha - 2.0d0*igb5_beta*psi + 3.0d0*igb5_gamma*psi**2)
        end if
    end do

    ! AMBER's Debye-Huckel screening factor for salt concentration in mol/L.
    ! The same exponential screening applies to GB and ALPB.
    kappa = 0.73d0 * sqrt(0.10806d0 * mysol%saltcon)
    inv_intdiel = 1.0d0/mysol%intdiel
    inv_extdiel = 1.0d0/mysol%extdiel

    geometric_arad = .false.
    alpb_shift = 0.0d0
    if( mysol%alpb .and. top%natoms > 0 ) then
        arad = mysol%arad
        if( arad == 0.0d0 ) then
            geometric_arad = .true.
            ! Sigalov et al. estimate A from the inertia of uniform-density
            ! spheres with the mbondi2 radii. The weights represent volumes.
            weights = radius**3
            total_weight = sum(weights)
            center = matmul(geo%crd(:,1:top%natoms), weights) / total_weight
            inertia = 0.0d0
            do i=1,top%natoms
                displacement = geo%crd(:,i) - center
                do axis=1,3
                    inertia(:,axis) = inertia(:,axis) - weights(i) * displacement * displacement(axis)
                    inertia(axis,axis) = inertia(axis,axis) + weights(i) * &
                                         (sum(displacement**2) + 0.4d0*radius(i)**2)
                end do
            end do
            determinant = inertia(1,1)*inertia(2,2)*inertia(3,3) &
                        + 2.0d0*inertia(1,2)*inertia(1,3)*inertia(2,3) &
                        - inertia(1,1)*inertia(2,3)**2 - inertia(2,2)*inertia(1,3)**2 &
                        - inertia(3,3)*inertia(1,2)**2
            arad = sqrt(2.5d0/total_weight) * determinant**(1.0d0/6.0d0)
        end if

        ! ALPB scales both inverse dielectrics and shifts the inverse GB distance.
        alpb_factor = igb5_alpb_alpha * mysol%intdiel / mysol%extdiel
        inv_intdiel = inv_intdiel / (1.0d0 + alpb_factor)
        inv_extdiel = inv_extdiel / (1.0d0 + alpb_factor)
        alpb_shift = alpb_factor / arad
    end if

    ! Sum the diagonal self terms and every distinct pair, including bonded pairs.
    energy = 0.0d0
    if( gradient ) then
        denergy_dborn = 0.0d0
        denergy_dshift = 0.0d0
    end if
    do i=1,top%natoms
        do j=i,top%natoms
            charge_product = charge(i) * charge(j)
            if( i == j ) then
                fgb = born(i)
                charge_product = 0.5d0 * charge_product
            else
                displacement = geo%crd(:,i) - geo%crd(:,j)
                r2 = sum(displacement**2)
                born_product = born(i) * born(j)
                exponent = r2/(4.0d0 * born_product)
                overlap = exp(-exponent)
                fgb = sqrt(r2 + born_product * overlap)
            end if
            screened_dielectric = inv_extdiel * exp(-kappa * fgb)
            dielectric = inv_intdiel - screened_dielectric
            energy = energy - charge_product * dielectric * (1.0d0/fgb + alpb_shift)
            if( .not. gradient ) cycle

            denergy_dfgb = igb5_coulomb * charge_product * (dielectric/fgb**2 - &
                           kappa*screened_dielectric*(1.0d0/fgb + alpb_shift))
            denergy_dshift = denergy_dshift - igb5_coulomb * charge_product * dielectric
            if( i == j ) then
                denergy_dborn(i) = denergy_dborn(i) + denergy_dfgb
            else
                pair_gradient = denergy_dfgb * (1.0d0 - 0.25d0*overlap)/fgb * displacement
                geo%grd(:,i) = geo%grd(:,i) + pair_gradient
                geo%grd(:,j) = geo%grd(:,j) - pair_gradient

                denergy_dproduct = denergy_dfgb * overlap * (1.0d0 + exponent)/(2.0d0*fgb)
                denergy_dborn(i) = denergy_dborn(i) + denergy_dproduct * born(j)
                denergy_dborn(j) = denergy_dborn(j) + denergy_dproduct * born(i)
            end if
        end do
    end do
    geo%solel_ene = igb5_coulomb * energy

    if( .not. gradient ) return

    ! Propagate the Born-radius derivatives back through the ordered screening pairs.
    do i=1,top%natoms
        do j=1,top%natoms
            if( i == j ) cycle
            displacement = geo%crd(:,i) - geo%crd(:,j)
            r = sqrt(sum(displacement**2))
            if( r == 0.0d0 ) cycle
            call screened_integral(intrinsic(i),screened(j),r,contribution,dintegral_dr)
            pair_gradient = denergy_dborn(i) * born_integral(i) * dintegral_dr/r * displacement
            geo%grd(:,i) = geo%grd(:,i) + pair_gradient
            geo%grd(:,j) = geo%grd(:,j) - pair_gradient
        end do
    end do

    if( geometric_arad ) then
        do col=1,3
            col2 = mod(col,3) + 1
            col3 = mod(col2,3) + 1
            do row=1,3
                row2 = mod(row,3) + 1
                row3 = mod(row2,3) + 1
                cofactor(row,col) = inertia(row2,col2)*inertia(row3,col3) - inertia(row2,col3)*inertia(row3,col2)
            end do
        end do
        trace_cofactor = cofactor(1,1) + cofactor(2,2) + cofactor(3,3)
        ! The center derivative cancels because the weighted displacements sum to zero.
        ! The ALPB shift is proportional to det(inertia)**(-1/6).
        do i=1,top%natoms
            displacement = geo%crd(:,i) - center
            geo%grd(:,i) = geo%grd(:,i) - denergy_dshift * alpb_shift * weights(i)/(3.0d0*determinant) * &
                           (trace_cofactor*displacement - matmul(cofactor,displacement))
        end do
    end if

end subroutine evaluate_igb5

! ------------------------------------------------------------------------------

! Integrate the screened sphere of j outside the intrinsic sphere of i.
subroutine screened_integral(ri,sj,r,contribution,derivative)

    implicit none
    real(DEVDP), intent(in)             :: ri, sj, r
    real(DEVDP), intent(out)            :: contribution
    real(DEVDP), intent(out), optional  :: derivative
    real(DEVDP)                         :: lower, upper, dlower, factor, log_ratio, inverse_square_diff
    logical                             :: encloses
    ! --------------------------------------------------------------------------

    contribution = 0.0d0
    if( present(derivative) ) derivative = 0.0d0
    upper = r + sj
    if( upper <= ri ) return
    if( r == 0.0d0 ) then
        contribution = 1.0d0/ri - 1.0d0/sj
        return
    end if

    lower = max(ri, abs(r - sj))
    encloses = sj - r > ri
    factor = (r*r - sj*sj)/(4.0d0*r)
    inverse_square_diff = 1.0d0/upper**2 - 1.0d0/lower**2
    log_ratio = log(lower/upper)
    contribution = 0.5d0 * (1.0d0/lower - 1.0d0/upper + factor*inverse_square_diff + log_ratio/(2.0d0*r))
    if( encloses ) contribution = contribution + 1.0d0/ri - 1.0d0/lower

    if( present(derivative) ) then
        dlower = 0.0d0
        if( abs(r - sj) > ri ) dlower = sign(1.0d0,r - sj)
        derivative = 0.5d0 * (-dlower/lower**2 + 1.0d0/upper**2 &
                     + 0.25d0*(1.0d0 + (sj/r)**2)*inverse_square_diff &
                     + 2.0d0*factor*(dlower/lower**3 - 1.0d0/upper**3) &
                     + (dlower/lower - 1.0d0/upper - log_ratio/r)/(2.0d0*r))
        if( encloses ) derivative = derivative + dlower/lower**2
    end if

end subroutine screened_integral

!===============================================================================
! Subroutine: evaluate_gbsa1
!===============================================================================

subroutine evaluate_gbsa1(mysol,top,geo,gradient)

    use ffdev_topology_dat
    use ffdev_geometry_dat

    implicit none
    class(AMBERGBSAType)    :: mysol
    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo
    logical, intent(in)    :: gradient
    ! --------------------------------------------
    real(DEVDP)     :: radius(top%natoms), coeff(4,top%natoms), cap_ij(top%natoms)
    real(DEVDP)     :: distance, sum_ij, sum_jk, sum_products, neighbor_area, area
    real(DEVDP)     :: cap_ij_gradient(3,top%natoms), weight
    integer         :: neighbors(top%natoms), num_neighbors, nj, nk
    integer         :: i, j, k, ti, z, heavy_bonds, letter
    character(2)    :: type_name
    ! --------------------------------------------------------------------------

    do i=1,top%natoms
        ti = top%atoms(i)%typeid
        z = top%atom_types(ti)%z
        type_name = top%atom_types(ti)%name(1:2)
        do k=1,len(type_name)
            letter = iachar(type_name(k:k))
            if( letter >= iachar('a') .and. letter <= iachar('z') ) &
                type_name(k:k) = achar(letter - iachar('a') + iachar('A'))
        end do
        heavy_bonds = 0
        do k=1,top%atoms(i)%nbonds
            j = top%atoms(i)%bonded(k)
            if( top%atom_types(top%atoms(j)%typeid)%z /= 1 ) heavy_bonds = heavy_bonds + 1
        end do

        select case(z)
            case(6)
                radius(i) = 1.70d0
                coeff(:,i) = lcpo_carbon_sp3(:,1)
                if( top%atoms(i)%nbonds == 4 ) then
                    if( heavy_bonds >= 1 .and. heavy_bonds <= 4 ) coeff(:,i) = lcpo_carbon_sp3(:,heavy_bonds)
                else if( heavy_bonds >= 2 .and. heavy_bonds <= 3 ) then
                    coeff(:,i) = lcpo_carbon_sp2(:,heavy_bonds)
                end if
            case(8)
                radius(i) = 1.60d0
                select case(type_name)
                    case('O')
                        coeff(:,i) = lcpo_oxygen_o
                    case('O2')
                        coeff(:,i) = lcpo_oxygen_o2
                    case default
                        coeff(:,i) = lcpo_oxygen(:,1)
                        if( heavy_bonds == 2 ) coeff(:,i) = lcpo_oxygen(:,2)
                end select
            case(7)
                radius(i) = 1.65d0
                coeff(:,i) = lcpo_nitrogen_n3(:,1)
                if( heavy_bonds >= 1 .and. heavy_bonds <= 3 ) then
                    if( type_name == 'N3' ) then
                        coeff(:,i) = lcpo_nitrogen_n3(:,heavy_bonds)
                    else
                        coeff(:,i) = lcpo_nitrogen(:,heavy_bonds)
                    end if
                end if
            case(16)
                radius(i) = 1.90d0
                coeff(:,i) = lcpo_sulfur
                if( type_name == 'SH' ) coeff(:,i) = lcpo_sulfur_sh
            case(15)
                radius(i) = 1.90d0
                coeff(:,i) = lcpo_phosphorus(:,3)
                if( heavy_bonds == 4 ) coeff(:,i) = lcpo_phosphorus(:,4)
            case default
                select case(type_name)
                    case('MG')
                        radius(i) = 1.18d0
                        coeff(:,i) = lcpo_oxygen(:,2)
                    case('F')
                        radius(i) = 1.47d0
                        coeff(:,i) = lcpo_oxygen_o
                    case default
                        radius(i) = 1.70d0
                        coeff(:,i) = lcpo_carbon_sp2(:,2)
                end select
                if( z == 1 .or. type_name(1:1) == 'Z' ) then
                    radius(i) = 0.0d0
                    coeff(:,i) = 0.0d0
                end if
        end select
        radius(i) = radius(i) + lcpo_probe
    end do

    area = 0.0d0
    do i=1,top%natoms
        if( radius(i) <= 2.5d0 ) cycle
        num_neighbors = 0
        do j=1,top%natoms
            if( j == i .or. radius(j) <= 2.5d0 ) cycle
            distance = sqrt(sum((geo%crd(:,i) - geo%crd(:,j))**2))
            if( distance >= radius(i) + radius(j) ) cycle
            num_neighbors = num_neighbors + 1
            neighbors(num_neighbors) = j
            cap_ij(num_neighbors) = cap_area(radius(i), radius(j), distance)
            if( gradient ) cap_ij_gradient(:,num_neighbors) = cap_gradient(i,j,distance)
        end do
        ! sander's LCPO sum skips atoms with an empty overlap list.
        if( num_neighbors == 0 ) cycle

        sum_ij = sum(cap_ij(1:num_neighbors))
        sum_jk = 0.0d0
        sum_products = 0.0d0
        do nj=1,num_neighbors
            j = neighbors(nj)
            neighbor_area = 0.0d0
            do nk=1,num_neighbors
                if( nk == nj ) cycle
                k = neighbors(nk)
                distance = sqrt(sum((geo%crd(:,j) - geo%crd(:,k))**2))
                if( distance >= radius(j) + radius(k) ) cycle
                neighbor_area = neighbor_area + cap_area(radius(j), radius(k), distance)
                if( gradient ) then
                    weight = mysol%surften * (coeff(3,i) + coeff(4,i)*cap_ij(nj))
                    call add_pair_gradient(j,k,weight*cap_gradient(j,k,distance))
                end if
            end do
            sum_jk = sum_jk + neighbor_area
            sum_products = sum_products + cap_ij(nj)*neighbor_area
            if( gradient ) then
                weight = mysol%surften * (coeff(2,i) + coeff(4,i)*neighbor_area)
                call add_pair_gradient(i,j,weight*cap_ij_gradient(:,nj))
            end if
        end do
        area = area + coeff(1,i)*4.0d0*DEV_PI*radius(i)**2 + coeff(2,i)*sum_ij &
                    + coeff(3,i)*sum_jk + coeff(4,i)*sum_products
    end do
    geo%solnp_ene = mysol%surften * area

contains

    real(DEVDP) function cap_area(ri,rj,distance)
        real(DEVDP), intent(in) :: ri, rj, distance

        ! The LCPO cap on sphere i covered by sphere j.
        if( distance > 0.0d0 ) then
            cap_area = DEV_PI*ri*(2.0d0*ri - distance - (ri**2 - rj**2)/distance)
        else if( ri < rj ) then
            cap_area = 4.0d0*DEV_PI*ri**2
        else if( ri > rj ) then
            cap_area = 0.0d0
        else
            cap_area = 2.0d0*DEV_PI*ri**2
        end if
    end function cap_area

    function cap_gradient(i,j,distance) result(cartesian)
        integer, intent(in)     :: i, j
        real(DEVDP), intent(in) :: distance
        real(DEVDP)             :: cartesian(3), slope

        cartesian = 0.0d0
        if( distance > 0.0d0 ) then
            slope = DEV_PI*radius(i)*((radius(i)**2 - radius(j)**2)/distance**2 - 1.0d0)
            cartesian = slope/distance * (geo%crd(:,i) - geo%crd(:,j))
        end if
    end function cap_gradient

    subroutine add_pair_gradient(i,j,cartesian)
        integer, intent(in)     :: i, j
        real(DEVDP), intent(in) :: cartesian(3)

        geo%grd(:,i) = geo%grd(:,i) + cartesian
        geo%grd(:,j) = geo%grd(:,j) - cartesian
    end subroutine add_pair_gradient

end subroutine evaluate_gbsa1

!===============================================================================
! Subroutine: ffdev_amber_gbsa_calc_energy
!===============================================================================

subroutine ffdev_amber_gbsa_calc_energy(mysol,top,geo)

    use ffdev_topology_dat
    use ffdev_geometry_dat
    use ffdev_utils

    implicit none
    class(AMBERGBSAType)    :: mysol
    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo
    ! --------------------------------------------------------------------------

    select case(mysol%igb)
        case(5)
            call evaluate_igb5(mysol,top,geo,.false.)
        case default
            call ffdev_utils_exit(DEV_ERR,1,'igb not implemented in ffdev_amber_gbsa_calc_energy')
    end select

    select case(mysol%gbsa)
        case(0)
            ! nothing to be here
        case(1)
            call evaluate_gbsa1(mysol,top,geo,.false.)
        case default
            call ffdev_utils_exit(DEV_ERR,1,'gbsa not implemented in ffdev_amber_gbsa_calc_energy')
    end select

end subroutine ffdev_amber_gbsa_calc_energy

!===============================================================================
! Subroutine: ffdev_amber_gbsa_calc_gradient
!===============================================================================

subroutine ffdev_amber_gbsa_calc_gradient(mysol,top,geo)

    use ffdev_topology_dat
    use ffdev_geometry_dat
    use ffdev_utils

    implicit none
    class(AMBERGBSAType)    :: mysol
    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo
    ! --------------------------------------------------------------------------

    select case(mysol%igb)
        case(5)
            call evaluate_igb5(mysol,top,geo,.true.)
        case default
            call ffdev_utils_exit(DEV_ERR,1,'igb not implemented in ffdev_amber_gbsa_calc_gradient')
    end select

    select case(mysol%gbsa)
        case(0)
            ! nothing to be here
        case(1)
            call evaluate_gbsa1(mysol,top,geo,.true.)
        case default
            call ffdev_utils_exit(DEV_ERR,1,'gbsa not implemented in ffdev_amber_gbsa_calc_gradient')
    end select

end subroutine ffdev_amber_gbsa_calc_gradient

! ------------------------------------------------------------------------------

end module ffdev_amber_gbsa
