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

module ffdev_restraints

use ffdev_geometry_dat, only: GEOMETRY, RESTRAINT, DIS_FC, ANG_FC
use ffdev_geometry, only: ffdev_geometry_init, ffdev_geometry_copy, ffdev_geometry_destroy, &
                          ffdev_geometry_get_length, ffdev_geometry_get_angle, ffdev_geometry_get_dihedral, &
                          ffdev_geometry_get_dihedral_deviation
use ffdev_constants
use ffdev_variables

contains

! ==============================================================================
! subroutine ffdev_restraints_reset_gradient(geo)
! Allocate restraint derivatives only for callers that request them.
! ==============================================================================

subroutine ffdev_restraints_reset_gradient(geo)

    implicit none
    type(GEOMETRY) :: geo

    if( .not. associated(geo%rst_grd) ) allocate(geo%rst_grd(3,geo%natoms))
    geo%rst_grd = 0.0d0

end subroutine ffdev_restraints_reset_gradient

! ==============================================================================
! subroutine ffdev_restraints_get_penalty
! including gradient
! ==============================================================================

subroutine ffdev_restraints_get_penalty(geo)

    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: i
    ! --------------------------------------------------------------------------

    ! reset penalty
    call ffdev_restraints_reset_gradient(geo)
    geo%rst_energy = 0.0d0

    do i=1,geo%nrst
        select case(trim(geo%rst(i)%cvtype))
            case('B')
                call ffdev_restraints_get_bond_penalty(geo,i)
            case('A')
                call ffdev_restraints_get_angle_penalty(geo,i)
            case('D')
                call ffdev_restraints_get_torsion_penalty(geo,i)
            case default
                call ffdev_utils_exit(DEV_ERR,1,'Unsupported CV in ffdev_restraints_get_penalty!')
        end select
    end do

end subroutine ffdev_restraints_get_penalty

! ==============================================================================
! subroutine ffdev_restraints_get_hessian
! Cartesian Hessian of the restraint energy at fixed driving targets.
! For each CV q, differentiate K*(q-target)*grad(q) on its own atoms.
! With exact constraints, differentiate lambda*grad(q) at fixed multipliers.
! ==============================================================================

subroutine ffdev_restraints_get_hessian(geo,hess,info,lambda)

    use ffdev_jacobian, only: ffdev_jacobian_cv_column
    use ffdev_utils, only: vcross

    implicit none
    type(GEOMETRY),intent(in)   :: geo
    real(DEVDP),intent(out)     :: hess(:,:,:,:)
    integer,intent(out)         :: info
    real(DEVDP),optional,intent(in) :: lambda(:)
    ! --------------------------------------------
    type(RESTRAINT)             :: cv
    integer,target              :: local(4) = [1,2,3,4]
    integer                     :: i,j,k,l,m,n
    real(DEVDP)                 :: x(3,4),dx(3,4),dq(3,4),ddq(3,4),col(12)
    real(DEVDP)                 :: fc,delta,f(3),g(3),h(3),a(3),b(3)
    real(DEVDP)                 :: df(3),dg(3),dh(3),da(3),db(3),unit(3),du(3)
    real(DEVDP)                 :: f2,g2,a2,b2,fg,hg,dfg,dhg,scale
    ! --------------------------------------------------------------------------

    hess = 0.0d0
    do i=1,geo%nrst
        ! A positive status identifies an undefined or nonsmooth restraint.
        info = i
        associate(rst => geo%rst(i))
            cv%cvtype = rst%cvtype
            cv%trg_value = rst%trg_value
            select case(cv%cvtype)
                case('B')
                    n = 2
                    fc = DIS_FC
                case('A')
                    n = 3
                    fc = ANG_FC
                case('D')
                    n = 4
                    fc = ANG_FC
                case default
                    return
            end select
            cv%ai => local(:n)
            x(:,:n) = geo%crd(:,rst%ai(:n))
            f = x(:,1)-x(:,2)
            f2 = dot_product(f,f)
            if( f2 == 0.0d0 ) return
            if( n >= 3 ) then
                g = x(:,3)-x(:,2)
                if( n == 4 ) g = -g
                g2 = dot_product(g,g)
                a = vcross(f,g)
                a2 = dot_product(a,a)
                if( a2 == 0.0d0 ) return
                ! The optimizer clips 1/sin(theta) below this threshold.
                if( n == 3 .and. a2 <= 1.0d-6*f2*g2 ) return
                unit = a/sqrt(a2)
            end if
            if( n == 4 ) then
                h = x(:,4)-x(:,3)
                b = vcross(h,g)
                b2 = dot_product(b,b)
                if( b2 == 0.0d0 ) return
                fg = dot_product(f,g)/g2
                hg = dot_product(h,g)/g2
            end if

            delta = ffdev_restraints_cv_value(x,cv)
            if( n == 4 ) then
                delta = ffdev_geometry_get_dihedral_deviation(delta,cv%trg_value)
                if( abs(delta) >= DEV_PI-sqrt(epsilon(delta)) ) return
            else
                delta = delta-cv%trg_value
            end if
            call ffdev_jacobian_cv_column(x,cv,col)
            dq = reshape(col,[3,4])

            ! Differentiate each Cartesian component of the CV gradient.
            do j=1,n
                do k=1,3
                    dx = 0.0d0
                    dx(k,j) = 1.0d0
                    df = dx(:,1)-dx(:,2)
                    select case(n)
                        case(2)
                            ddq(:,1) = (df-dq(:,1)*dq(k,j))/sqrt(f2)
                            ddq(:,2) = -ddq(:,1)
                        case(3)
                            dg = dx(:,3)-dx(:,2)
                            da = vcross(df,g)+vcross(f,dg)
                            du = (da-unit*dot_product(unit,da))/sqrt(a2)
                            ddq(:,1) = (vcross(df,unit)+vcross(f,du)-2*dot_product(f,df)*dq(:,1))/f2
                            ddq(:,3) = (vcross(du,g)+vcross(unit,dg)-2*dot_product(g,dg)*dq(:,3))/g2
                            ddq(:,2) = -ddq(:,1)-ddq(:,3)
                        case(4)
                            dg = dx(:,2)-dx(:,3)
                            dh = dx(:,4)-dx(:,3)
                            da = vcross(df,g)+vcross(f,dg)
                            db = vcross(dh,g)+vcross(h,dg)
                            scale = dot_product(g,dg)/g2
                            dfg = (dot_product(df,g)+dot_product(f,dg))/g2-2*fg*scale
                            dhg = (dot_product(dh,g)+dot_product(h,dg))/g2-2*hg*scale
                            ddq(:,1) = -sqrt(g2)*da/a2+dq(:,1)*(scale-2*dot_product(a,da)/a2)
                            ddq(:,4) =  sqrt(g2)*db/b2+dq(:,4)*(scale-2*dot_product(b,db)/b2)
                            ddq(:,2) = -(1+fg)*ddq(:,1)-hg*ddq(:,4)-dfg*dq(:,1)-dhg*dq(:,4)
                            ddq(:,3) = -ddq(:,1)-ddq(:,2)-ddq(:,4)
                    end select
                    do l=1,n
                        m = rst%ai(l)
                        if( present(lambda) ) then
                            hess(:,m,k,rst%ai(j)) = hess(:,m,k,rst%ai(j))+lambda(i)*ddq(:,l)
                        else
                            hess(:,m,k,rst%ai(j)) = hess(:,m,k,rst%ai(j))+fc*(dq(:,l)*dq(k,j)+delta*ddq(:,l))
                        end if
                    end do
                end do
            end do
        end associate
    end do
    info = 0

end subroutine ffdev_restraints_get_hessian

! ==============================================================================
! subroutine ffdev_restraints_driving_init
! ==============================================================================

subroutine ffdev_restraints_driving_init(geo)

    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: i
    ! --------------------------------------------------------------------------

    ! get current - initial RST value
    call ffdev_restraints_get_values(geo)

    ! setup start and stop values
    do i=1,geo%nrst
        geo%rst(i)%start_value = geo%rst(i)%value
        geo%rst(i)%stop_value = geo%rst(i)%trg_value
    end do

end subroutine ffdev_restraints_driving_init

! ==============================================================================
! subroutine ffdev_restraints_driving
! ==============================================================================

subroutine ffdev_restraints_driving(geo,istep,totsteps)

    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    integer         :: istep
    integer         :: totsteps
    ! --------------------------------------------
    integer         :: i
    real(DEVDP)     :: diff
    ! --------------------------------------------------------------------------

    if( istep .gt. totsteps ) return
    if( istep .lt. 0 ) return

    ! update target value
    do i=1,geo%nrst
        select case(trim(geo%rst(i)%cvtype))
            case('B')
                diff = geo%rst(i)%stop_value - geo%rst(i)%start_value
            case('A')
                diff = geo%rst(i)%stop_value - geo%rst(i)%start_value
            case('D')
                diff = ffdev_geometry_get_dihedral_deviation(geo%rst(i)%stop_value,geo%rst(i)%start_value)
            case default
                call ffdev_utils_exit(DEV_ERR,1,'Unsupported CV in ffdev_restraints_driving!')
        end select

        geo%rst(i)%trg_value = geo%rst(i)%start_value +  diff * real(istep,DEVDP) / real(totsteps,DEVDP)
    end do

end subroutine ffdev_restraints_driving

! ==============================================================================
! subroutine ffdev_restraints_get_penalty_only
! without gradient
! ==============================================================================

subroutine ffdev_restraints_get_penalty_only(geo)

    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: i
    real(DEVDP)     :: actv,tv,dev
    ! --------------------------------------------------------------------------

    ! reset penalty
    geo%rst_energy = 0.0d0

    call ffdev_restraints_get_values(geo)

    do i=1,geo%nrst
        tv = geo%rst(i)%trg_value
        actv = geo%rst(i)%value
        select case(trim(geo%rst(i)%cvtype))
            case('B')
                dev = actv - tv
                geo%rst_energy = geo%rst_energy + 0.5d0*DIS_FC*dev**2
            case('A')
                dev = actv - tv
                geo%rst_energy = geo%rst_energy + 0.5d0*ANG_FC*dev**2
            case('D')
                dev = ffdev_geometry_get_dihedral_deviation(actv,tv)
                geo%rst_energy = geo%rst_energy + 0.5d0*ANG_FC*dev**2
            case default
                call ffdev_utils_exit(DEV_ERR,1,'Unsupported CV in ffdev_restraints_get_penalty_only!')
        end select
    end do

end subroutine ffdev_restraints_get_penalty_only

! ==============================================================================
! subroutine ffdev_restraints_get_penalty_num
! ==============================================================================

subroutine ffdev_restraints_get_penalty_num(geo)

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------------------------------------
    type(GEOMETRY)  :: tmp_geo
    real(DEVDP)     :: d,ene1,ene2
    integer         :: i,j
    ! --------------------------------------------------------------------------

    d = 5.0d-4  ! differentiation parameter

    call ffdev_restraints_reset_gradient(geo)

    ! calculate base penalty
    call ffdev_restraints_get_penalty_only(geo)

    ! init temporary geometry object
    call ffdev_geometry_init(tmp_geo)
    call ffdev_geometry_copy(tmp_geo,geo)

    ! gradient by numerical differentiation
    do i=1,geo%natoms
        do j=1,3
            ! left
            tmp_geo%crd(j,i) = geo%crd(j,i) + d
            call ffdev_restraints_get_penalty_only(tmp_geo)
            ene1 = tmp_geo%rst_energy

            ! right
            tmp_geo%crd(j,i) = geo%crd(j,i) - d
            call ffdev_restraints_get_penalty_only(tmp_geo)
            ene2 = tmp_geo%rst_energy

            ! gradient
            geo%rst_grd(j,i) = 0.5d0*(ene1-ene2)/d

            ! move back
            tmp_geo%crd(j,i) = geo%crd(j,i)
        end do
    end do

    ! release temporary geometry object
    call ffdev_geometry_destroy(tmp_geo)

end subroutine ffdev_restraints_get_penalty_num

! ==============================================================================
! subroutine ffdev_restraints_get_values
! ==============================================================================

subroutine ffdev_restraints_get_values(geo)

    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: i
    ! --------------------------------------------------------------------------

    do i=1,geo%nrst
        geo%rst(i)%value = ffdev_restraints_cv_value(geo%crd,geo%rst(i))
    end do

end subroutine ffdev_restraints_get_values

! ==============================================================================

real(DEVDP) function ffdev_restraints_cv_value(crd,rst) result(value)

    use ffdev_utils

    implicit none
    real(DEVDP),intent(in)     :: crd(:,:)
    type(RESTRAINT),intent(in) :: rst

    associate(ai => rst%ai)
        select case(rst%cvtype)
            case('B')
                value = ffdev_geometry_get_length(crd,ai(1),ai(2))
            case('A')
                value = ffdev_geometry_get_angle(crd,ai(1),ai(2),ai(3))
            case('D')
                value = ffdev_geometry_get_dihedral(crd,ai(1),ai(2),ai(3),ai(4))
            case default
                call ffdev_utils_exit(DEV_ERR,1,'Unsupported CV in ffdev_restraints_cv_value!')
        end select
    end associate

end function ffdev_restraints_cv_value

! ==============================================================================
! subroutine ffdev_restraints_summary
! ==============================================================================

subroutine ffdev_restraints_summary(unid,geo,drvmod)

    use ffdev_utils

    implicit none
    integer         :: unid
    type(GEOMETRY)  :: geo
    logical         :: drvmod
    ! --------------------------------------------
    integer         :: i
    real(DEVDP)     :: actv,tv,dev,sta,sto
    ! --------------------------------------------------------------------------

    if( geo%nrst .le. 0 ) then
        return
    end if

    write(unid,10)
    if( drvmod ) then
        write(unid,120)
        write(unid,130)
    else    
        write(unid,20)
        write(unid,30)
    end if

    call ffdev_restraints_get_values(geo)

    do i=1,geo%nrst
        select case(trim(geo%rst(i)%cvtype))
            case('B')
                actv = geo%rst(i)%value
                tv = geo%rst(i)%trg_value
                dev = actv - tv
                sta = geo%rst(i)%start_value
                sto = geo%rst(i)%stop_value
            case('A')
                actv = geo%rst(i)%value * DEV_R2D
                tv = geo%rst(i)%trg_value * DEV_R2D
                dev = actv - tv
                sta = geo%rst(i)%start_value * DEV_R2D
                sto = geo%rst(i)%stop_value * DEV_R2D
            case('D')
                actv = geo%rst(i)%value 
                tv = geo%rst(i)%trg_value 
                dev = ffdev_geometry_get_dihedral_deviation(actv,tv)
                actv = actv * DEV_R2D
                tv = tv * DEV_R2D
                dev = dev * DEV_R2D
                sta = geo%rst(i)%start_value * DEV_R2D
                sto = geo%rst(i)%stop_value * DEV_R2D
            case default
                call ffdev_utils_exit(DEV_ERR,1,'Unsupported CV in ffdev_restraints_summary!')
        end select
        if( drvmod ) then
            write(unid,140) i, geo%rst(i)%cvtype, tv, actv, dev, sta, sto
        else
            write(unid,40) i, geo%rst(i)%cvtype, tv, actv, dev
        end if
    end do

 10 format('# Geometry Restraint Summary')
 20 format('# ID  Type  Target value Current val.  Deviation  ')
 30 format('# --- ----- ------------ ------------ ------------')
 40 format(I5,1X,A5,1X,F12.6,1X,F12.6,1X,F12.6)

 120 format('# ID  Type  Target value Current val.  Deviation   Start value  Stop value  ')
 130 format('# --- ----- ------------ ------------ ------------ ------------ ------------')
 140 format(I5,1X,A5,1X,F12.6,1X,F12.6,1X,F12.6,1X,F12.6,1X,F12.6)

end subroutine ffdev_restraints_summary

! ==============================================================================
! subroutine ffdev_restraints_get_bond_penalty
! ==============================================================================

subroutine ffdev_restraints_get_bond_penalty(geo,cvidx)

    implicit none
    type(GEOMETRY)  :: geo
    integer         :: cvidx
    ! --------------------------------------------
    integer         :: i,j
    real(DEVDP)     :: b,db,dv,rij(3)
    ! --------------------------------------------------------------------------

    ! bond atoms
    i  = geo%rst(cvidx)%ai(1)
    j  = geo%rst(cvidx)%ai(2)

    ! calculate rij
    rij(:) = geo%crd(:,j) - geo%crd(:,i)

    ! calculate penalty
    b = sqrt ( rij(1)**2 + rij(2)**2 + rij(3)**2 )
    db = b - geo%rst(cvidx)%trg_value
    geo%rst(cvidx)%value = 0.5*DIS_FC*db**2
    geo%rst_energy = geo%rst_energy + geo%rst(cvidx)%value

    ! calculate gradient
    dv = DIS_FC*db/b
    geo%rst_grd(:,j) = geo%rst_grd(:,j) + rij(:)*dv
    geo%rst_grd(:,i) = geo%rst_grd(:,i) - rij(:)*dv

end subroutine ffdev_restraints_get_bond_penalty

! ==============================================================================
! subroutine ffdev_restraints_get_angle_penalty
! ==============================================================================

subroutine ffdev_restraints_get_angle_penalty(geo,cvidx)

    implicit none
    type(GEOMETRY)  :: geo
    integer         :: cvidx
    ! --------------------------------------------
    integer         :: i,j,k
    real(DEVDP)     :: bji2inv,bjk2inv,bjiinv,bjkinv,scp,angv,da,dv,f1
    real(DEVDP)     :: rji(3),rjk(3),di(3),dk(3)
    ! --------------------------------------------------------------------------

    ! angle atoms
    i  = geo%rst(cvidx)%ai(1)
    j  = geo%rst(cvidx)%ai(2)
    k  = geo%rst(cvidx)%ai(3)

    ! calculate rji and rjk
    rji(:) = geo%crd(:,i) - geo%crd(:,j)
    rjk(:) = geo%crd(:,k) - geo%crd(:,j)

    ! calculate bjiinv and bjkinv and their squares
    bji2inv = 1.0d0/(rji(1)**2 + rji(2)**2 + rji(3)**2 )
    bjk2inv = 1.0d0/(rjk(1)**2 + rjk(2)**2 + rjk(3)**2 )
    bjiinv = sqrt(bji2inv)
    bjkinv = sqrt(bjk2inv)

        ! calculate scp and angv
    scp = ( rji(1)*rjk(1) + rji(2)*rjk(2) + rji(3)*rjk(3) )
    scp = scp * bjiinv*bjkinv
    if ( scp .gt.  1.0d0 ) then
        scp =  1.0d0
    else if ( scp .lt. -1.0d0 ) then
        scp = -1.0d0
    end if
    angv = acos(scp)

    ! calculate energy
    da = angv - geo%rst(cvidx)%trg_value
    geo%rst(cvidx)%value = 0.5*ANG_FC*da**2
    geo%rst_energy = geo%rst_energy + geo%rst(cvidx)%value

    ! calculate gradient
    dv = ANG_FC*da

    f1 = sin ( angv )
    if ( abs(f1) .lt. 1.0d-3 ) then
        ! sin(0.1 deg) = 1.7e-3
        ! this is set for angles close to 0 deg or 180 deg by 0.1 deg
        ! the aim is to avoid division be zero
        f1 = -1.0d3
    else
        f1 = -1.0d0 / f1
    end if

    di(:) = f1 * ( rjk(:)*bjiinv*bjkinv - scp*rji(:)*bji2inv )
    dk(:) = f1 * ( rji(:)*bjiinv*bjkinv - scp*rjk(:)*bjk2inv )

    geo%rst_grd(:,i) = geo%rst_grd(:,i) + dv*di(:)
    geo%rst_grd(:,k) = geo%rst_grd(:,k) + dv*dk(:)
    geo%rst_grd(:,j) = geo%rst_grd(:,j) - dv*( di(:) + dk(:) )

end subroutine ffdev_restraints_get_angle_penalty

! ==============================================================================
! subroutine ffdev_restraints_get_torsion_penalty
! ==============================================================================

subroutine ffdev_restraints_get_torsion_penalty(geo,cvidx)

    implicit none
    type(GEOMETRY)  :: geo
    integer         :: cvidx
    ! ------------------------------
    integer         :: i,j,k,l
    real(DEVDP)     :: f(3),g(3),h(3),dv,fg,hg,a2,b2,gv,scp,phi,a(3),b(3),da
    ! --------------------------------------------------------------------------

    ! source: 10.1002/(SICI)1096-987X(19960715)17:9<1132::AID-JCC5>3.0.CO;2-T

    i  = geo%rst(cvidx)%ai(1)
    j  = geo%rst(cvidx)%ai(2)
    k  = geo%rst(cvidx)%ai(3)
    l  = geo%rst(cvidx)%ai(4)

    f(:) = geo%crd(:,i) - geo%crd(:,j)
    g(:) = geo%crd(:,j) - geo%crd(:,k)
    h(:) = geo%crd(:,l) - geo%crd(:,k)

    a(1) = f(2)*g(3) - f(3)*g(2)
    a(2) = f(3)*g(1) - f(1)*g(3)
    a(3) = f(1)*g(2) - f(2)*g(1)

    b(1) = h(2)*g(3) - h(3)*g(2)
    b(2) = h(3)*g(1) - h(1)*g(3)
    b(3) = h(1)*g(2) - h(2)*g(1)

    fg = dot_product(f,g)
    hg = dot_product(h,g)
    a2 = a(1)**2 + a(2)**2 + a(3)**2
    b2 = b(1)**2 + b(2)**2 + b(3)**2
    gv = sqrt( g(1)**2 + g(2)**2 + g(3)**2 )

    ! calculate scp and phi
    scp = (a(1)*b(1)+a(2)*b(2)+a(3)*b(3))/sqrt(a2*b2)
    if ( scp .gt.  1.0 ) then
            scp =  1.0
            phi = acos(1.0)    ! const
    else if ( scp .lt. -1.0 ) then
            scp = -1.0
            phi = acos(-1.0)   ! const
    else
        phi = acos( scp )
    end if
    if( g(1)*(a(2)*b(3)-a(3)*b(2)) &
       +g(2)*(a(3)*b(1)-a(1)*b(3)) &
       +g(3)*(a(1)*b(2)-a(2)*b(1)) .gt. 0) then
                phi = -phi
    end if

    ! deviation and value
    da = ffdev_geometry_get_dihedral_deviation(phi,geo%rst(cvidx)%trg_value)
    geo%rst(cvidx)%value = 0.5*ANG_FC*da**2
    geo%rst_energy = geo%rst_energy + geo%rst(cvidx)%value

    ! contribution to grad
    dv = ANG_FC*da

    ! calculate gradient
    geo%rst_grd(:,i) = geo%rst_grd(:,i) + dv*( -gv/a2*a(:) )
    geo%rst_grd(:,j) = geo%rst_grd(:,j) + dv*(  (gv/a2 + fg/(a2*gv))*a(:) - hg/(b2*gv)*b(:) )
    geo%rst_grd(:,k) = geo%rst_grd(:,k) + dv*(  (hg/(b2*gv) - gv/b2)*b(:) - fg/(a2*gv)*a(:) )
    geo%rst_grd(:,l) = geo%rst_grd(:,l) + dv*( gv/b2*b(:) )

end subroutine ffdev_restraints_get_torsion_penalty

! ------------------------------------------------------------------------------

end module ffdev_restraints
