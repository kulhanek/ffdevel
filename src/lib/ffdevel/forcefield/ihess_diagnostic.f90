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

module ffdev_ihess_diagnostic

use ieee_arithmetic, only: ieee_is_finite
use ffdev_jacobian
use ffdev_geometry_dat, only: GEOMETRY, RESTRAINT
use ffdev_topology_dat, only: TOPOLOGY
use ffdev_utils, only: vcross

implicit none
private
public :: ffdev_ihess_diagnostic_point, ffdev_ihess_diagnostic_totals, ffdev_ihess_diagnostic_diagonal

real(DEVDP),parameter :: STEP = 1.0d-4           ! maximum Cartesian displacement (Angstrom)
real(DEVDP),parameter :: ZERO_GRAD = 1.0d-12    ! kcal/mol/Angstrom
real(DEVDP),parameter :: ABS_TOL = 1.0d-6       ! kcal/mol/Angstrom
real(DEVDP),parameter :: REL_TOL = 1.0d-4
character(11),parameter :: MODES(2) = [character(11) :: 'full','constraints']

type,public :: IHESS_STATS
    logical     :: printed = .false.
    integer     :: eligible = 0
    integer     :: paired = 0
    real(DEVDP) :: weight = 0.0d0
    real(DEVDP) :: squares(3) = 0.0d0   ! raw, corrected and correction differences
end type IHESS_STATS

contains

! ==============================================================================
! defined_coordinate checks ordered atom indices ai at Cartesian coordinates x
! (Angstrom). Reject collapsed bonds and ill-conditioned angle/torsion planes.
! ==============================================================================

logical function defined_coordinate(x,ai)

    real(DEVDP),intent(in) :: x(:,:)
    integer,intent(in)     :: ai(:)
    ! -------------------------------------------
    integer                :: j
    real(DEVDP)            :: u(3),v(3)
    ! --------------------------------------------------------------------------

    defined_coordinate = .false.
    if( any(ai < 1) .or. any(ai > size(x,2)) ) return
    do j=2,size(ai)
        if( any(ai(:j-1) == ai(j)) ) return
        v = x(:,ai(j)) - x(:,ai(j-1))
        if( norm2(v) < 1.0d-10 ) return
        v = v/norm2(v)
        if( j > 2 ) then
            if( norm2(vcross(u,v)) <= 1.0d-3 ) return
        end if
        u = v
    end do
    defined_coordinate = .true.

end function defined_coordinate

! ==============================================================================
! build_columns returns valid and the unscaled Jacobian jac at x (Angstrom)
! for either the ordered CV list cvs or the complete topology top.
! ==============================================================================

subroutine build_columns(top,x,jac,valid,cvs)

    type(TOPOLOGY),intent(in)           :: top
    real(DEVDP),intent(in)              :: x(:,:)
    real(DEVDP),intent(out)             :: jac(:,:)
    logical,intent(out)                 :: valid
    type(RESTRAINT),optional,intent(in) :: cvs(:)
    ! -------------------------------------------
    integer                             :: i,n
    ! --------------------------------------------------------------------------

    valid = .false.
    if( .not. all(ieee_is_finite(x)) ) return
    if( present(cvs) ) then
        if( size(jac,2) /= size(cvs) ) return
        do i=1,size(cvs)
            select case(cvs(i)%cvtype)
                case('B')
                    n = 2
                case('A')
                    n = 3
                case('D')
                    n = 4
                case default
                    return
            end select
            if( .not. associated(cvs(i)%ai) ) return
            if( size(cvs(i)%ai) /= n ) return
            if( .not. defined_coordinate(x,cvs(i)%ai) ) return
            call ffdev_jacobian_cv_column(x,cvs(i),jac(:,i))
        end do
    else
        if( size(jac,2) /= top%nbonds + top%nangles + top%ndihedrals ) return
        do i=1,top%nbonds
            associate(b => top%bonds(i))
                if( .not. defined_coordinate(x,[b%ai,b%aj]) ) return
            end associate
        end do
        do i=1,top%nangles
            associate(a => top%angles(i))
                if( .not. defined_coordinate(x,[a%ai,a%aj,a%ak]) ) return
            end associate
        end do
        do i=1,top%ndihedrals
            associate(d => top%dihedrals(i))
                if( .not. defined_coordinate(x,[d%ai,d%aj,d%ak,d%al]) ) return
            end associate
        end do
        call ffdev_jacobian_calc_all(top,x,jac)
    end if
    valid = all(ieee_is_finite(jac))

end subroutine build_columns

! ==============================================================================
! ffdev_ihess_diagnostic_diagonal returns signed projected stiffness d and
! validity for inverse Jacobian row v at x (Angstrom). Differentiate columns
! of top or optional cvs with fixed internal energy derivatives coeff (kcal/mol
! per Angstrom or radian). h bounds each Cartesian displacement in Angstrom.
! ==============================================================================

subroutine ffdev_ihess_diagnostic_diagonal(top,x,v,coeff,h,d,valid,cvs)

    type(TOPOLOGY),intent(in)           :: top
    real(DEVDP),intent(in)              :: x(:,:),v(:),coeff(:),h
    real(DEVDP),intent(out)             :: d
    logical,intent(out)                 :: valid
    type(RESTRAINT),optional,intent(in) :: cvs(:)
    ! -------------------------------------------
    real(DEVDP)                         :: scale,dx(3,top%natoms),plus(size(v))
    real(DEVDP),allocatable             :: jac(:,:)
    ! --------------------------------------------------------------------------

    valid = .false.
    if( any(shape(x) /= [3,top%natoms]) .or. size(v) /= size(x) .or. h <= 0 ) return
    if( .not. ieee_is_finite(h) .or. size(v) == 0 ) return
    if( .not. all(ieee_is_finite(v)) .or. .not. all(ieee_is_finite(coeff)) ) return
    scale = maxval(abs(v))
    if( scale == 0 ) then
        d = 0.0d0
        valid = .true.
        return
    end if

    ! Normalize before scaling to avoid dividing h by a tiny row norm.
    dx = reshape(h*(v/scale),shape(x))
    allocate(jac(size(v),size(coeff)))
    call build_columns(top,x+dx,jac,valid,cvs)
    if( .not. valid ) return
    plus = matmul(jac,coeff)
    call build_columns(top,x-dx,jac,valid,cvs)
    if( .not. valid ) return
    d = dot_product(v,plus-matmul(jac,coeff))*scale/(2*h)
    valid = ieee_is_finite(d)

end subroutine ffdev_ihess_diagnostic_diagonal

! ==============================================================================
! report_side computes corrections d and validity for selected topology rows
! at the QM or MM geometry geo of top. constraints selects the RST representation.
! d uses kcal/mol/Angstrom^2 for bonds and kcal/mol/rad^2 for angles.
! ==============================================================================

subroutine report_side(top,geo,qm,constraints,rows,d,valid)

    use ffdev_gradient, only: ffdev_gradient_all

    type(TOPOLOGY),intent(in) :: top
    type(GEOMETRY),intent(in) :: geo
    logical,intent(in)        :: qm,constraints
    integer,intent(in)        :: rows(:)
    real(DEVDP),intent(out)   :: d(:)
    logical,intent(out)       :: valid(:)
    ! -------------------------------------------
    type(GEOMETRY)            :: scratch
    real(DEVDP),allocatable,target :: work_x(:,:),work_g(:,:)
    real(DEVDP),pointer       :: x(:,:),gradient(:,:),hessian(:,:,:,:)
    real(DEVDP),allocatable   :: jac(:,:),inverse(:,:),cv_inverse(:,:),coeff(:),g(:)
    real(DEVDP)               :: residual,gnorm
    integer                   :: i,m,n,ncv,rank
    logical                   :: ok
    character(2)              :: side
    ! --------------------------------------------------------------------------

    ! The target loader sets independent flags. The analytical MM Hessian
    ! driver produces the matching physical gradient, separate from rst_grd.
    valid = .false.
    side = merge('QM','MM',qm)
    write(DEV_OUT,'(3a)',advance='no') '# ',side,' '
    if( qm ) then
        if( .not. geo%trg_grd_loaded .or. .not. associated(geo%trg_grd) ) then
            write(DEV_OUT,'(a)') 'N/A (QM gradient not available)'
            return
        end if
        if( .not. geo%trg_crd_loaded .or. .not. geo%trg_hess_loaded ) goto 900
        x => geo%trg_crd
        gradient => geo%trg_grd
        hessian => geo%trg_hess
    else
        x => geo%crd
        gradient => geo%grd
        hessian => geo%hess
    end if
    if( geo%natoms /= top%natoms ) goto 900
    if( .not. associated(x) .or. .not. associated(hessian) ) goto 900
    if( any(shape(x) /= [3,top%natoms]) ) goto 900
    if( any(shape(hessian) /= [shape(x),shape(x)]) ) goto 900
    if( .not. all(ieee_is_finite(hessian)) ) goto 900
    if( associated(gradient) ) then
        if( any(shape(gradient) /= shape(x)) ) goto 900
        if( .not. all(ieee_is_finite(gradient)) ) goto 900
    end if

    ! Keep the legacy native-unit projection even for constraint corrections.
    m = size(x)
    n = top%nbonds + top%nangles + top%ndihedrals
    allocate(jac(m,n),inverse(n,m))
    call build_columns(top,x,jac,ok)
    if( .not. ok ) then
        write(DEV_OUT,'(a)') 'N/A (undefined topology coordinate)'
        return
    end if
    ! A detached MM gradient can be reconstructed only while the Hamiltonian
    ! is current. Do not trigger nonbonded parameter updates during reporting.
    if( .not. associated(gradient) ) then
        if( qm .or. top%nb_params_update ) goto 900
        allocate(work_x(3,top%natoms),work_g(3,top%natoms))
        work_x = x
        scratch%natoms = top%natoms
        scratch%crd => work_x
        scratch%grd => work_g
        call ffdev_gradient_all(top,scratch)
        if( .not. all(ieee_is_finite(work_g)) ) goto 900
        gradient => work_g
    end if
    g = reshape(gradient,[m])
    gnorm = norm2(g)
    call ffdev_jacobian_inverse(jac,inverse,numerical_rank=rank)
    write(DEV_OUT,'(a,es16.8,a,i0,a,i0)') '|g|=',gnorm,' topology rank=',rank,'/',n
    if( rank < n ) write(DEV_OUT,'(a)') '# Warning: rank deficient topology, minimum-norm representation'

    if( constraints ) then
        ncv = geo%nrst
        write(DEV_OUT,'(a,i0)') '# CV count=',ncv
        if( ncv == 0 ) then
            if( .not. qm .and. geo%trg_crd_optimized .and. .not. geo%trg_crd_optfailed .and. gnorm <= ABS_TOL ) then
                write(DEV_OUT,'(a,es16.8,a)',advance='no') '# Unconstrained stationary MM, rank=0 residual=',gnorm,' rel='
                if( gnorm > ZERO_GRAD ) then
                    write(DEV_OUT,'(a)') '1'
                else
                    write(DEV_OUT,'(a)') 'N/A'
                end if
                valid = .true.
                d = 0.0d0
            else
                write(DEV_OUT,'(a)') '# N/A (no active constraints or unverified stationarity)'
            end if
            return
        end if
        if( qm .or. .not. geo%trg_crd_optimized ) then
            write(DEV_OUT,'(a)') '# Approximate scan CVs, constraint provenance unverified'
        else if( geo%exact_constraints ) then
            write(DEV_OUT,'(a)') '# Exact MM constraints'
        else if( geo%trg_crd_optfailed ) then
            write(DEV_OUT,'(a)') '# Approximate scan CVs, MM optimization failed'
        else
            write(DEV_OUT,'(a)') '# Approximate harmonic restraints, finite target offsets possible'
        end if

        ! For L = E + lambda*c the fixed coefficients are -lambda.
        if( .not. associated(geo%rst) ) goto 910
        if( size(geo%rst) /= ncv ) goto 910
        deallocate(jac)
        allocate(jac(m,ncv),cv_inverse(ncv,m))
        call build_columns(top,x,jac,ok,geo%rst)
        if( .not. ok ) goto 910
        call ffdev_jacobian_inverse(jac,cv_inverse,numerical_rank=rank)
        write(DEV_OUT,'(a,i0,a,i0)') '# CV rank=',rank,'/',ncv
        if( rank < ncv ) write(DEV_OUT,'(a)') '# Warning: minimum-norm multipliers, individual values are not unique'
        coeff = matmul(cv_inverse,g)
        do i=1,ncv
            associate(r => geo%rst(i))
                write(DEV_OUT,'(a,i0,3a,es18.10,a,*(1x,i0))') '# CV ',i,' ',trim(r%cvtype),' lambda=',-coeff(i), &
                    merge(' kcal/mol/Angstrom atoms',' kcal/mol/rad      atoms',r%cvtype == 'B'),r%ai
            end associate
        end do
    else
        coeff = matmul(inverse,g)
    end if

    ! The same residual tests gradient reconstruction or constrained stationarity.
    if( constraints ) then
        write(DEV_OUT,'(a)',advance='no') '# Stationarity'
    else
        write(DEV_OUT,'(a)',advance='no') '# Reconstruction'
    end if
    residual = norm2(g-matmul(jac,coeff))
    write(DEV_OUT,'(a,es16.8,a)',advance='no') ' residual=',residual,' rel='
    if( gnorm > ZERO_GRAD ) then
        write(DEV_OUT,'(es16.8)') residual/gnorm
    else
        write(DEV_OUT,'(a)') 'N/A'
    end if
    if( residual > max(ABS_TOL,REL_TOL*gnorm) ) then
        if( constraints ) then
            write(DEV_OUT,'(a)') '# Warning: nonstationary, approximate constraint-normal correction only'
        else
            write(DEV_OUT,'(a)') '# Warning: incomplete gradient reconstruction, approximate correction'
        end if
    end if

    do i=1,size(rows)
        if( constraints ) then
            call ffdev_ihess_diagnostic_diagonal(top,x,inverse(rows(i),:),coeff,STEP,d(i),valid(i),geo%rst)
        else
            call ffdev_ihess_diagnostic_diagonal(top,x,inverse(rows(i),:),coeff,STEP,d(i),valid(i))
        end if
    end do
    if( any(.not. valid) ) write(DEV_OUT,'(a)') '# Warning: undefined displaced derivative'
    return

900 write(DEV_OUT,'(a)') 'N/A (missing or invalid Cartesian data)'
    return
910 write(DEV_OUT,'(a)') '# N/A (missing or undefined CV)'

end subroutine report_side

! ==============================================================================
! ffdev_ihess_diagnostic_point prints selected bond or angle rows of top and
! geo for mode, filtering inactive types when onlyffopt is true. Accumulate
! paired statistics stats with the point weight w, once per selected row.
! ==============================================================================

subroutine ffdev_ihess_diagnostic_point(top,geo,angles,onlyffopt,mode,w,stats)

    type(TOPOLOGY),intent(in)     :: top
    type(GEOMETRY),intent(in)     :: geo
    logical,intent(in)            :: angles,onlyffopt
    character(*),intent(in)       :: mode
    real(DEVDP),intent(in)        :: w
    type(IHESS_STATS),intent(inout) :: stats(2)
    ! -------------------------------------------
    integer                       :: i,j,k,n,offset,idx,tid,atoms(3)
    integer,allocatable           :: rows(:)
    real(DEVDP),pointer           :: qm(:),mm(:)
    real(DEVDP),allocatable       :: d(:,:)
    logical,allocatable           :: valid(:,:)
    real(DEVDP)                   :: delta(3),raw(2)
    character(19)                 :: fields(9)
    ! --------------------------------------------------------------------------

    ! Report only. Never feed these convention-dependent values back into
    ! the cached diagonals, decomposition, objective or SIA.
    if( mode == 'none' .or. w <= 0 ) return
    offset = merge(top%nbonds,0,angles)
    allocate(rows(merge(top%nangles,top%nbonds,angles)))
    if( angles ) then
        qm => geo%trg_ihess_angles
        mm => geo%ihess_angles
    else
        qm => geo%trg_ihess_bonds
        mm => geo%ihess_bonds
    end if
    n = 0
    do i=1,size(rows)
        if( onlyffopt ) then
            if( angles ) then
                if( .not. top%angle_types(top%angles(i)%at)%ffoptactive ) cycle
            else
                if( .not. top%bond_types(top%bonds(i)%bt)%ffoptactive ) cycle
            end if
        end if
        n = n + 1
        rows(n) = offset + i
    end do

    allocate(d(n,2),valid(n,2))
    do k=1,2
        if( mode /= 'both' .and. mode /= MODES(k) ) cycle
        stats(k)%printed = .true.
        write(DEV_OUT,'(a)') '# Internal Hessian geometric correction (diagnostic only)'
        write(DEV_OUT,'(5a)') '# Realm ',merge('angle_k','bond_k ',angles),' mode ',trim(MODES(k)), &
                              merge(' kcal/mol/rad^2     ',' kcal/mol/Angstrom^2',angles)
        write(DEV_OUT,'(a,es10.3,3(a,es10.3))') '# Step (Angstrom)=',STEP,' zero |g| (kcal/mol/Angstrom)=',ZERO_GRAD, &
                                              ' abs tol (kcal/mol/Angstrom)=',ABS_TOL,' rel tol=',REL_TOL
        if( n == 0 ) then
            write(DEV_OUT,'(a)') '# N/A (no selected coordinates)'
            cycle
        end if
        call report_side(top,geo,.true.,k == 2,rows(:n),d(:,1),valid(:,1))
        call report_side(top,geo,.false.,k == 2,rows(:n),d(:,2),valid(:,2))
        write(DEV_OUT,'(a,9a20)') '# Index   Type    Atom indices  ','H(QM)','C(QM)','Hc(QM)','H(MM)','C(MM)','Hc(MM)', &
                                   'Delta','DeltaC','CorrD'
        stats(k)%eligible = stats(k)%eligible + n
        do i=1,n
            idx = rows(i) - offset
            if( angles ) then
                associate(a => top%angles(idx))
                    tid = a%at
                    atoms = [a%ai,a%aj,a%ak]
                end associate
            else
                associate(b => top%bonds(idx))
                    tid = b%bt
                    atoms = [b%ai,b%aj,0]
                end associate
            end if
            fields = 'N/A'
            raw = [qm(idx),mm(idx)]
            do j=1,2
                if( .not. ieee_is_finite(raw(j)) ) then
                    valid(i,j) = .false.
                    cycle
                end if
                write(fields(3*j-2),'(es19.10e3)') raw(j)
                if( valid(i,j) ) write(fields(3*j-1:3*j),'(es19.10e3)') d(i,j),raw(j)-d(i,j)
            end do
            if( all(ieee_is_finite(raw)) ) write(fields(7),'(es19.10e3)') raw(2)-raw(1)
            if( all(valid(i,:)) ) then
                delta(1) = raw(2)-raw(1)
                delta(3) = d(i,2)-d(i,1)
                delta(2) = delta(1)-delta(3)
                write(fields(8:9),'(es19.10e3)') delta(2:3)
                stats(k)%paired = stats(k)%paired + 1
                stats(k)%weight = stats(k)%weight + w
                stats(k)%squares = stats(k)%squares + w*delta**2
            end if
            write(DEV_OUT,'(2i7,3i6.0,9(1x,a19))') idx,tid,atoms,adjustr(fields)
        end do
    end do

end subroutine ffdev_ihess_diagnostic_point

! ==============================================================================
! ffdev_ihess_diagnostic_totals reports weighted paired RMS values from stats
! for the requested mode and realm (angles or bonds), in stiffness units.
! ==============================================================================

subroutine ffdev_ihess_diagnostic_totals(stats,mode,angles)

    type(IHESS_STATS),intent(in) :: stats(2)
    character(*),intent(in)      :: mode
    logical,intent(in)           :: angles
    ! -------------------------------------------
    integer                      :: k
    ! --------------------------------------------------------------------------

    do k=1,2
        if( mode /= 'both' .and. mode /= MODES(k) ) cycle
        associate(s => stats(k))
            write(DEV_OUT,'(5a,i0,a,i0)') '# Paired ',merge('angle_k','bond_k ',angles),' ',trim(MODES(k)), &
                                          ' eligible=',s%eligible,' paired=',s%paired
            write(DEV_OUT,'(3a)',advance='no') '# RMS Delta DeltaC CorrD (', &
                trim(merge('kcal/mol/rad^2     ','kcal/mol/Angstrom^2',angles)),')'
            if( s%weight > 0 ) then
                write(DEV_OUT,'(3es19.10e3)') sqrt(s%squares/s%weight)
            else
                write(DEV_OUT,'(a)') ' N/A'
            end if
        end associate
    end do

end subroutine ffdev_ihess_diagnostic_totals

end module ffdev_ihess_diagnostic
