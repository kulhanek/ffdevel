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

module ffdev_nbmode_LJ

use ffdev_constants
use ffdev_variables

contains

!===============================================================================
! subroutine ffdev_energy_nb_LJ
!===============================================================================

subroutine ffdev_energy_nb_LJ(top,geo,pgrd)

    use ffdev_topology_dat
    use ffdev_geometry_dat

    implicit none
    type(TOPOLOGY)  :: top
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    real(DEVDP),optional,intent(inout) :: pgrd(:)
    real(DEVDP),allocatable :: dq(:),sum6(:),sum12(:)
    integer         :: ip,i,j,dt,nbt
    real(DEVDP)     :: inv_scee,inv_scnb,aLJa,bLJa,crgij,dxa1,dxa2,dxa3
    real(DEVDP)     :: r2,r2a,ra,r6a,V_aa,V_bb,V_ee
    ! --------------------------------------------------------------------------

    geo%ele14_ene = 0.0d0
    geo%rep14_ene = 0.0d0
    geo%dis14_ene = 0.0d0

    geo%ele_ene = 0.0d0
    geo%rep_ene = 0.0d0
    geo%dis_ene = 0.0d0

    if( present(pgrd) ) then
        allocate(dq(top%natoms),sum6(top%nnb_types),sum12(top%nnb_types))
        dq = 0.0d0
        sum6 = 0.0d0
        sum12 = 0.0d0
    end if

    do ip=1,top%nb_size
        i     = top%nb_list(ip)%ai
        j     = top%nb_list(ip)%aj
        dt    = top%nb_list(ip)%dt

        crgij = top%nb_list(ip)%q1 * top%nb_list(ip)%q2
        aLJa  = top%nb_list(ip)%pa1
        bLJa  = top%nb_list(ip)%c6

        dxa1  = geo%crd(1,i) - geo%crd(1,j)
        dxa2  = geo%crd(2,i) - geo%crd(2,j)
        dxa3  = geo%crd(3,i) - geo%crd(3,j)

        r2    = dxa1*dxa1 + dxa2*dxa2 + dxa3*dxa3
        r2a   = 1.0d0/r2
        ra    = sqrt(r2a)
        r6a   = r2a*r2a*r2a

        V_ee  =   crgij*ra
        V_aa  =   aLJa*r6a*r6a
        V_bb  = - bLJa*r6a

        if( dt .eq. 0 ) then
            inv_scee = 1.0d0
            inv_scnb = 1.0d0
            geo%ele_ene = geo%ele_ene + V_ee
            geo%rep_ene = geo%rep_ene + V_aa
            geo%dis_ene = geo%dis_ene + V_bb
        else
            inv_scee = glb_iscee * top%dihedral_types(dt)%inv_scee
            inv_scnb = glb_iscnb * top%dihedral_types(dt)%inv_scnb

            geo%ele14_ene = geo%ele14_ene + inv_scee * V_ee
            geo%rep14_ene = geo%rep14_ene + inv_scnb * V_aa
            geo%dis14_ene = geo%dis14_ene + inv_scnb * V_bb
        end if

        if( .not. present(pgrd) ) cycle
        if( dt > 0 ) then
            ! Scaling parameters are stored as reciprocals in the topology.
            associate(tp => top%dihedral_types(dt))
                call add(tp%prm_scee, -V_ee*inv_scee*tp%inv_scee)
                call add(tp%prm_scnb, -(V_aa+V_bb)*inv_scnb*tp%inv_scnb)
                call add(top%prm_glb_scee, -V_ee*inv_scee*glb_iscee)
                call add(top%prm_glb_scnb, -(V_aa+V_bb)*inv_scnb*glb_iscnb)
            end associate
        end if

        dq(i) = dq(i) + inv_scee*ra*top%nb_list(ip)%q2
        dq(j) = dq(j) + inv_scee*ra*top%nb_list(ip)%q1
        nbt = top%nb_list(ip)%nbt
        sum6(nbt) = sum6(nbt) + inv_scnb*r6a
        sum12(nbt) = sum12(nbt) + inv_scnb*r6a*r6a
    end do

    if( .not. present(pgrd) ) return
    dq = dq * ele_qscale * sqrt(332.05221729d0)
    call charge_gradients()
    do nbt=1,top%nnb_types
        if( sum6(nbt) == 0.0d0 .and. sum12(nbt) == 0.0d0 ) cycle
        associate(tp => top%nb_types(nbt))
            if( ApplyCombiningRules .and. tp%ti /= tp%tj ) then
                call mixed_gradients(tp,tp%nbii,tp%nbjj)
                call mixed_gradients(tp,tp%nbjj,tp%nbii)
            else
                call add(tp%prm_eps, tp%r0**12*sum12(nbt) - 2*tp%r0**6*sum6(nbt))
                call add(tp%prm_r0, 12*tp%eps*(tp%r0**11*sum12(nbt) - tp%r0**5*sum6(nbt)))
            end if
        end associate
    end do

contains

    subroutine add(idx,value)
        integer,intent(in) :: idx
        real(DEVDP),intent(in) :: value
        if( idx > 0 ) pgrd(idx) = pgrd(idx) + value
    end subroutine

    subroutine charge_gradients()
        integer :: first,last,k,ndep
        real(DEVDP) :: correction

        ! Each independent atom displaces an equal share of the dependent charges.
        first = 1
        do while( first <= top%natoms )
            last = first
            if( top%atoms(first)%charge_group > 0 ) then
                do while( last < top%natoms )
                    if( top%atoms(last+1)%charge_group /= first ) exit
                    last = last + 1
                end do
            end if
            correction = 0.0d0
            ndep = 0
            do k=first,last
                if( top%atoms(k)%chrg_prm_id > 0 ) cycle
                correction = correction + dq(k)
                ndep = ndep + 1
            end do
            if( ndep > 0 ) correction = correction / ndep
            do k=first,last
                call add(top%atoms(k)%chrg_prm_id,dq(k)-correction)
            end do
            first = last+1
        end do
    end subroutine

    subroutine mixed_gradients(pair,ii,jj)
        type(NB_TYPE),intent(in) :: pair
        integer,intent(in) :: ii,jj
        real(DEVDP) :: rep,dis,de,dr,weight,x,y

        ! Differentiate the mixed pair with respect to the first like type.
        rep = pair%eps*pair%r0**12*sum12(nbt)
        dis = -2*pair%eps*pair%r0**6*sum6(nbt)
        associate(a => top%nb_types(ii), b => top%nb_types(jj))
            de = 0.0d0
            dr = 0.0d0
            select case(lj_comb_rules)
                case(LJ_COMB_RULE_LB,LJ_COMB_RULE_FH)
                    dr = 6*pair%eps*(pair%r0**11*sum12(nbt) - pair%r0**5*sum6(nbt))
                    if( lj_comb_rules == LJ_COMB_RULE_FH ) then
                        de = 2*(b%eps/(a%eps+b%eps))**2 * (pair%r0**12*sum12(nbt) - 2*pair%r0**6*sum6(nbt))
                    else if( a%eps > 0.0d0 ) then
                        de = 0.5d0*(rep+dis)/a%eps
                    end if
                case(LJ_COMB_RULE_WH)
                    if( a%eps > 0.0d0 ) de = 0.5d0*(rep+dis)/a%eps
                    if( a%r0 > 0.0d0 ) dr = (3*(rep+dis) + 3*rep*(a%r0/pair%r0)**6)/a%r0
                case(LJ_COMB_RULE_KG)
                    ! Kong mixes the repulsive and attractive coefficients separately.
                    x = (a%eps*a%r0**12)**(1.0d0/13.0d0)
                    y = (b%eps*b%r0**12)**(1.0d0/13.0d0)
                    weight = x/(x+y)
                    de = (weight*rep + 0.5d0*dis)/a%eps
                    dr = (12*weight*rep + 3*dis)/a%r0
            end select
            call add(a%prm_eps,de)
            call add(a%prm_r0,dr)
        end associate
    end subroutine

end subroutine ffdev_energy_nb_LJ

!===============================================================================
! subroutine ffdev_energy_nbpair_LJ
!===============================================================================

subroutine ffdev_energy_nbpair_LJ(nbpair,r,nbene)

    use ffdev_topology_dat

    implicit none
    type(NB_PAIR)           :: nbpair
    real(DEVDP)             :: r
    type(NB_PAIR_ENERGY)    :: nbene
    ! --------------------------------------------
    real(DEVDP)     :: aLJa,bLJa
    real(DEVDP)     :: r2,r2a,r6a,V_aa,V_bb
    ! --------------------------------------------------------------------------

    aLJa  = nbpair%pa1
    bLJa  = nbpair%c6

    r2    = r**2
    r2a   = 1.0d0/r2
    r6a   = r2a*r2a*r2a

    V_aa  =   aLJa*r6a*r6a
    V_bb  = - bLJa*r6a

    nbene%ele_ene = 0.0d0
    nbene%rep_ene = V_aa
    nbene%dis_ene = V_bb
    nbene%tot_ene = V_aa + V_bb

end subroutine ffdev_energy_nbpair_LJ

!===============================================================================
! subroutine ffdev_gradient_nb_LJ
!===============================================================================

subroutine ffdev_gradient_nb_LJ(top,geo)

    use ffdev_topology_dat
    use ffdev_geometry_dat

    implicit none
    type(TOPOLOGY)  :: top
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: ip,i,j,dt
    real(DEVDP)     :: inv_scee,inv_scnb,aLJa,bLJa,crgij,dxa1,dxa2,dxa3
    real(DEVDP)     :: r2,r2a,ra,r6a,V_ee,V_aa,V_bb,dva
    ! --------------------------------------------------------------------------

    geo%ele14_ene = 0.0d0
    geo%rep14_ene = 0.0d0
    geo%dis14_ene = 0.0d0

    geo%ele_ene = 0.0d0
    geo%rep_ene = 0.0d0
    geo%dis_ene = 0.0d0

    do ip=1,top%nb_size
        i     = top%nb_list(ip)%ai
        j     = top%nb_list(ip)%aj
        dt    = top%nb_list(ip)%dt

        crgij = top%nb_list(ip)%q1 * top%nb_list(ip)%q2
        aLJa  = top%nb_list(ip)%pa1
        bLJa  = top%nb_list(ip)%c6

        dxa1  = geo%crd(1,i) - geo%crd(1,j)
        dxa2  = geo%crd(2,i) - geo%crd(2,j)
        dxa3  = geo%crd(3,i) - geo%crd(3,j)

        r2    = dxa1*dxa1 + dxa2*dxa2 + dxa3*dxa3
        r2a   = 1.0d0/r2
        ra    = sqrt(r2a)
        r6a   = r2a*r2a*r2a

        V_ee  =   crgij*ra
        V_aa  =   aLJa*r6a*r6a
        V_bb  = - bLJa*r6a

        ! calculate energy
        if( dt .eq. 0 ) then
            geo%ele_ene = geo%ele_ene + V_ee
            geo%rep_ene = geo%rep_ene + V_aa
            geo%dis_ene = geo%dis_ene + V_bb

            dva = r2a*(V_ee + 12.0d0*V_aa + 6.0d0*V_bb)
        else
            inv_scee = glb_iscee * top%dihedral_types(dt)%inv_scee
            inv_scnb = glb_iscnb * top%dihedral_types(dt)%inv_scnb

            geo%ele14_ene = geo%ele14_ene + inv_scee * V_ee
            geo%rep14_ene = geo%rep14_ene + inv_scnb * V_aa
            geo%dis14_ene = geo%dis14_ene + inv_scnb * V_bb

            dva = r2a*(inv_scee*V_ee + inv_scnb*(12.0d0*V_aa + 6.0d0*V_bb))
        end if

        ! calculate gradient
        dxa1 = dva*dxa1
        dxa2 = dva*dxa2
        dxa3 = dva*dxa3

        geo%grd(1,i) = geo%grd(1,i) - dxa1
        geo%grd(2,i) = geo%grd(2,i) - dxa2
        geo%grd(3,i) = geo%grd(3,i) - dxa3

        geo%grd(1,j) = geo%grd(1,j) + dxa1
        geo%grd(2,j) = geo%grd(2,j) + dxa2
        geo%grd(3,j) = geo%grd(3,j) + dxa3
    end do

end subroutine ffdev_gradient_nb_LJ

!===============================================================================
! subroutine ffdev_hessian_nb_lj
!===============================================================================

subroutine ffdev_hessian_nb_lj(top,geo)

    use ffdev_topology
    use ffdev_geometry

    implicit none
    type(TOPOLOGY)  :: top
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: ip, i, j, nbt
    real(DEVDP)     :: inv_scee,inv_scnb,aLJa,bLJa,crgij,rij(3)
    real(DEVDP)     :: r2a,ra,r6a,Vela,V_aa,V_ba,dva
    real(DEVDP)     :: dn1,dn2,dn3,dn4,dn5,dn6
    real(DEVDP)     :: h11,h22,h33,h12,h13,h23,h21,h31,h32,hxx,hyy
    ! --------------------------------------------------------------------------

    geo%ele14_ene = 0.0d0
    geo%rep14_ene = 0.0d0
    geo%dis14_ene = 0.0d0

    geo%ele_ene = 0.0d0
    geo%rep_ene = 0.0d0
    geo%dis_ene = 0.0d0

    ! FIXME

    do ip=1,top%nb_size
        i = top%nb_list(ip)%ai
        j = top%nb_list(ip)%aj
        nbt = top%nb_list(ip)%nbt
        aLJa  = top%nb_types(nbt)%eps*top%nb_types(nbt)%r0**12
        bLJa  = 2.0d0*top%nb_types(nbt)%eps*top%nb_types(nbt)%r0**6
        crgij = top%atoms(i)%charge*top%atoms(j)%charge*332.05221729d0

        ! calculate dx, r and r2
        rij(:) = geo%crd(:,i) - geo%crd(:,j)

        r2a = rij(1)**2 + rij(2)**2 + rij(3)**2
        r2a = 1.0d0/r2a
        ra  = sqrt(r2a)
        r6a = r2a*r2a*r2a

        Vela = crgij*ra
        V_aa = aLJa*r6a*r6a
        V_ba = bLJa*r6a

        ! calculate energy
        if( top%nb_list(ip)%dt .eq. 0 ) then
            inv_scee = 1.0d0
            inv_scnb = 1.0d0
            geo%ele_ene = geo%ele_ene + Vela
            geo%rep_ene = geo%rep_ene + V_aa
            geo%dis_ene = geo%dis_ene - V_ba
            dva   = r2a*(Vela + 12.0d0*V_aa - 6.0d0*V_ba)
        else
            inv_scee = top%dihedral_types(top%nb_list(ip)%dt)%inv_scee
            inv_scnb = top%dihedral_types(top%nb_list(ip)%dt)%inv_scnb
            geo%ele14_ene = geo%ele14_ene + inv_scee*Vela
            geo%rep14_ene = geo%rep14_ene + inv_scnb*V_aa
            geo%dis14_ene = geo%dis14_ene - inv_scnb*V_ba
            dva   = r2a*(inv_scee*Vela + inv_scnb*(12.0d0*V_aa - 6.0d0*V_ba))
        end if

        ! calculate gradient
        geo%grd(:,i) = geo%grd(:,i) - rij(:)*dva
        geo%grd(:,j) = geo%grd(:,j) + rij(:)*dva

        dn1 = ra*r2a
        dn2 = ra*r2a*r2a
        dn3 = r2a**7
        dn4 = dn3*r2a
        dn5 = r2a**4
        dn6 = dn5*r2a

        ! calculate hessian
        ! ----------------------------------------
        hxx = 3.0d0*inv_scee*crgij*dn2 + 168.0d0*inv_scnb*aLJa*dn4 - 48.0d0*inv_scnb*bLJa*dn6
        hyy = crgij*inv_scee*dn1 + 12.0d0*inv_scnb*aLJa*dn3 - 6.0d0*inv_scnb*bLJa*dn5

        ! calculate hessian - diagonals
        h11 = hxx*rij(1)**2 - hyy
        h22 = hxx*rij(2)**2 - hyy
        h33 = hxx*rij(3)**2 - hyy

        geo%hess(1,i,1,i) = geo%hess(1,i,1,i) + h11
        geo%hess(2,i,2,i) = geo%hess(2,i,2,i) + h22
        geo%hess(3,i,3,i) = geo%hess(3,i,3,i) + h33

        geo%hess(1,j,1,j) = geo%hess(1,j,1,j) + h11
        geo%hess(2,j,2,j) = geo%hess(2,j,2,j) + h22
        geo%hess(3,j,3,j) = geo%hess(3,j,3,j) + h33

        ! calculate hessian - off-diagonals - common
        h12 = hxx*rij(1)*rij(2)
        h13 = hxx*rij(1)*rij(3)
        h23 = hxx*rij(2)*rij(3)

        geo%hess(1,i,2,i) = geo%hess(1,i,2,i) + h12
        geo%hess(1,i,3,i) = geo%hess(1,i,3,i) + h13
        geo%hess(2,i,3,i) = geo%hess(2,i,3,i) + h23

        geo%hess(2,i,1,i) = geo%hess(2,i,1,i) + h12
        geo%hess(3,i,1,i) = geo%hess(3,i,1,i) + h13
        geo%hess(3,i,2,i) = geo%hess(3,i,2,i) + h23

        geo%hess(1,j,2,j) = geo%hess(1,j,2,j) + h12
        geo%hess(1,j,3,j) = geo%hess(1,j,3,j) + h13
        geo%hess(2,j,3,j) = geo%hess(2,j,3,j) + h23

        geo%hess(2,j,1,j) = geo%hess(2,j,1,j) + h12
        geo%hess(3,j,1,j) = geo%hess(3,j,1,j) + h13
        geo%hess(3,j,2,j) = geo%hess(3,j,2,j) + h23

       ! calculate hessian - off-diagonals - cross
        h11 = hyy - hxx*rij(1)*rij(1)
        h12 =     - hxx*rij(1)*rij(2)
        h13 =     - hxx*rij(1)*rij(3)

        h21 =     - hxx*rij(2)*rij(1)
        h22 = hyy - hxx*rij(2)*rij(2)
        h23 =     - hxx*rij(2)*rij(3)

        h31 =     - hxx*rij(3)*rij(1)
        h32 =     - hxx*rij(3)*rij(2)
        h33 = hyy - hxx*rij(3)*rij(3)

        geo%hess(1,i,1,j) = geo%hess(1,i,1,j) + h11
        geo%hess(1,i,2,j) = geo%hess(1,i,2,j) + h12
        geo%hess(1,i,3,j) = geo%hess(1,i,3,j) + h13

        geo%hess(2,i,1,j) = geo%hess(2,i,1,j) + h21
        geo%hess(2,i,2,j) = geo%hess(2,i,2,j) + h22
        geo%hess(2,i,3,j) = geo%hess(2,i,3,j) + h23

        geo%hess(3,i,1,j) = geo%hess(3,i,1,j) + h31
        geo%hess(3,i,2,j) = geo%hess(3,i,2,j) + h32
        geo%hess(3,i,3,j) = geo%hess(3,i,3,j) + h33

        geo%hess(1,j,1,i) = geo%hess(1,j,1,i) + h11
        geo%hess(1,j,2,i) = geo%hess(1,j,2,i) + h21
        geo%hess(1,j,3,i) = geo%hess(1,j,3,i) + h31

        geo%hess(2,j,1,i) = geo%hess(2,j,1,i) + h12
        geo%hess(2,j,2,i) = geo%hess(2,j,2,i) + h22
        geo%hess(2,j,3,i) = geo%hess(2,j,3,i) + h32

        geo%hess(3,j,1,i) = geo%hess(3,j,1,i) + h13
        geo%hess(3,j,2,i) = geo%hess(3,j,2,i) + h23
        geo%hess(3,j,3,i) = geo%hess(3,j,3,i) + h33
    end do

end subroutine ffdev_hessian_nb_lj

! ------------------------------------------------------------------------------

end module ffdev_nbmode_LJ
