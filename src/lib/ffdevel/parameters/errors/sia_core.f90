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

module ffdev_sia_core

use ffdev_sia_dat, only: SIA_TYPE, SIA_BLOCK, SIA_HEADER
use ffdev_sia_analysis, only: ffdev_sia_diagnostics
use ffdev_constants
use ffdev_variables, only: DEV_OUT
use ffdev_topology_dat, only: TOPOLOGY
use ffdev_geometry_dat, only: GEOMETRY

implicit none
private
integer,parameter,public :: SIA_CONSTRAINT_FAILURE = -5
public :: ffdev_sia_parameter_label
public :: ffdev_sia_init, ffdev_sia_add_block, ffdev_sia_report
public :: ffdev_sia_geometry_response, ffdev_sia_geometry_block
public :: ffdev_sia_ihess_block
public :: ffdev_sia_energy_row, ffdev_sia_gradient_block

contains

! ==============================================================================
! subroutine ffdev_sia_init
! Resolve identities locally. Optimizer indices need not exist at summary time.
! ==============================================================================

subroutine ffdev_sia_init(sia)

    use ffdev_parameters_dat, only: params,nparams
    use ffdev_parameters, only: ffdev_prameters_get_root_parameter

    type(SIA_TYPE),intent(out)  :: sia
    ! --------------------------------------------
    integer                     :: k,n,col
    ! --------------------------------------------------------------------------

    if( .not. allocated(params) ) then
        allocate(sia%ids(0),sia%column(0))
        return
    end if
    n = count(params(1:nparams)%enabled .and. params(1:nparams)%identity == 0)
    allocate(sia%column(nparams),sia%ids(n))
    sia%column = 0
    col = 0
    do k=1,nparams
        if( .not. params(k)%enabled .or. params(k)%identity /= 0 ) cycle
        col = col+1
        sia%ids(col) = k
        sia%column(k) = col
    end do
    do k=1,nparams
        if( params(k)%identity == 0 ) cycle
        sia%column(k) = sia%column(ffdev_prameters_get_root_parameter(k))
    end do
    
end subroutine ffdev_sia_init

! ==============================================================================
! subroutine ffdev_sia_energy_row
! One energy observation in global parameter order. No target set or QM data
! are required. The topology must carry the parameter indices used by row.
! ==============================================================================

subroutine ffdev_sia_energy_row(top,geo,row,refgrad,scale)
    
    use ffdev_energy, only: ffdev_energy_pgrad

    type(TOPOLOGY)                  :: top
    type(GEOMETRY)                  :: geo
    real(DEVDP),intent(out)         :: row(:)
    real(DEVDP),optional,intent(in) :: refgrad(:),scale
    ! --------------------------------------------------------------------------

    call ffdev_energy_pgrad(top,geo,row)
    if( present(refgrad) ) row = row-refgrad
    if( present(scale) ) row = row*scale

end subroutine ffdev_sia_energy_row

! ==============================================================================
! subroutine ffdev_sia_add_block
! Append residual components in global parameter order, folding tied columns.
! The populated matrix is jac(1:nrows,:) and source holds set, geometry, component.
! ==============================================================================

subroutine ffdev_sia_add_block(sia,block,iset,igeo,folded)

    type(SIA_TYPE),intent(inout)    :: sia
    real(DEVDP),intent(in)          :: block(:,:)
    integer,intent(in)              :: iset,igeo
    logical,optional,intent(in)     :: folded
    ! --------------------------------------------
    integer                         :: first,last,k,col,capacity
    real(DEVDP),allocatable         :: tmp(:,:)
    integer,allocatable             :: source(:,:)
    ! --------------------------------------------------------------------------

    if( size(sia%ids) == 0 .or. size(block,1) == 0 ) return
    first = sia%nrows+1
    last = sia%nrows+size(block,1)
    capacity = 0
    if( allocated(sia%jac) ) capacity = size(sia%jac,1)
    if( last > capacity ) then
        capacity = max(last,2*capacity)
        allocate(tmp(capacity,size(sia%ids)),source(3,capacity))
        if( sia%nrows > 0 ) then
            tmp(1:sia%nrows,:) = sia%jac(1:sia%nrows,:)
            source(:,1:sia%nrows) = sia%source(:,1:sia%nrows)
        end if
        call move_alloc(tmp,sia%jac)
        call move_alloc(source,sia%source)
    end if
    do k=first,last
        sia%source(:,k) = [iset,igeo,k-first+1]
    end do
    if( present(folded) ) then
        if( folded ) then
            sia%jac(first:last,:) = block
            sia%nrows = last
            return
        end if
    end if
    sia%jac(first:last,:) = 0.0d0
    do k=1,size(sia%column)
        col = sia%column(k)
        if( col > 0 ) sia%jac(first:last,col) = sia%jac(first:last,col)+block(:,k)
    end do
    sia%nrows = last

end subroutine ffdev_sia_add_block

! ==============================================================================
! subroutine ffdev_sia_ihess_block
! Append weighted internal Hessian rows to sia for topology top and geometry
! geo (identified by iset and igeo). indices are full internal indices and
! weight is the effective point weight.
! offset converts them to bond or angle numbers for the matrix report.
! ==============================================================================

subroutine ffdev_sia_ihess_block(sia,top,geo,iset,igeo,indices,offset,weight)

    use ffdev_jacobian, only: ffdev_jacobian_calc_all, ffdev_jacobian_inverse
    use ffdev_hessian, only: ffdev_hessian_ihess_pgrad

    type(SIA_TYPE),intent(inout) :: sia
    type(TOPOLOGY),intent(inout) :: top
    type(GEOMETRY),intent(in)    :: geo
    integer,intent(in)           :: iset,igeo,indices(:),offset
    real(DEVDP),intent(in)       :: weight
    ! -------------------------------------------
    real(DEVDP),allocatable      :: jac(:,:),ijac(:,:),block(:,:)
    integer                      :: m,n,first
    ! --------------------------------------------------------------------------

    if( size(indices) == 0 .or. size(sia%ids) == 0 ) return
    sia%numerical = .true.
    if( weight < 0.0d0 ) sia%negative_weight = .true.
    if( sia%negative_weight .or. weight == 0.0d0 ) return

    ! Include even unselected coordinates in the redundant projection basis.
    m = 3*top%natoms
    n = top%nbonds + top%nangles + top%ndihedrals
    allocate(jac(m,n),ijac(n,m),block(size(indices),size(sia%column)))
    jac = 0.0d0
    call ffdev_jacobian_calc_all(top,geo%crd,jac)
    call ffdev_jacobian_inverse(jac,ijac)
    call ffdev_hessian_ihess_pgrad(top,geo,ijac,indices,block)

    ! Preserve topology numbering when OnlyFFOpt excludes some components.
    first = sia%nrows + 1
    block = sqrt(weight)*block
    call ffdev_sia_add_block(sia,block,iset,igeo)
    sia%source(3,first:sia%nrows) = indices - offset

end subroutine ffdev_sia_ihess_block

! ==============================================================================
! subroutine ffdev_sia_gradient_block
! Scale gradient rows for top and geo (iset,igeo) by sqrt(weight/denom) in sia.
! The CV transformation is constant at fixed geometry. For ZeroGrad remove
! the constrained span. For CVpGrad apply the Cartesian or generalized map.
! ==============================================================================

subroutine ffdev_sia_gradient_block(sia,top,geo,iset,igeo,denom,weight,basis,transform)

    use ffdev_gradient, only: ffdev_gradient_pgrad
    
    type(SIA_TYPE),intent(inout)    :: sia
    type(TOPOLOGY)                  :: top
    type(GEOMETRY),intent(in)       :: geo
    integer,intent(in)              :: iset,igeo,denom
    real(DEVDP),intent(in)          :: weight
    real(DEVDP),optional,intent(in) :: basis(:,:),transform(:,:)
    ! --------------------------------------------
    real(DEVDP),allocatable         :: mixed(:,:),projected(:,:)
    real(DEVDP)                     :: cutoff
    integer                         :: k
    ! --------------------------------------------------------------------------

    sia%numerical = .true.
    if( weight < 0.0d0 ) sia%negative_weight = .true.
    if( sia%negative_weight .or. weight == 0.0d0 .or. size(sia%ids) == 0 ) return
    allocate(mixed(3*geo%natoms,size(sia%column)))
    call ffdev_gradient_pgrad(top,geo,mixed)
    mixed = mixed*sqrt(weight/denom)
    ! A projection can annihilate an entire column. Test against the input
    ! scale since an all-noise output has no useful relative SVD tolerance.
    if( present(transform) ) then
        projected = matmul(transform,mixed)
        cutoff = sqrt(epsilon(1.0d0))*maxval(norm2(transform,dim=2))
        do k=1,size(mixed,2)
            if( norm2(projected(:,k)) <= cutoff*norm2(mixed(:,k)) ) projected(:,k) = 0.0d0
        end do
        call ffdev_sia_add_block(sia,projected,iset,igeo)
    else
        if( present(basis) ) then
            do k=1,size(mixed,2)
                cutoff = sqrt(epsilon(1.0d0))*norm2(mixed(:,k))
                mixed(:,k) = mixed(:,k)-matmul(basis,matmul(transpose(basis),mixed(:,k)))
                if( norm2(mixed(:,k)) <= cutoff ) mixed(:,k) = 0.0d0
            end do
        end if
        call ffdev_sia_add_block(sia,mixed,iset,igeo)
    end if

end subroutine ffdev_sia_gradient_block

! ==============================================================================
! subroutine ffdev_sia_geometry_response
! Differentiate the stationarity condition of the restrained minimum.
! Solve H dx/dp = -d(grad E)/dp in the space of internal displacements.
! Positive info identifies an undefined restraint. Negative info indicates
! insufficient atoms (-1), failed diagonalization (-2), negative curvature
! (-3), absence of positive modes (-4) or failed constraint factorization (-5).
! ==============================================================================

subroutine ffdev_sia_geometry_response(sia,top,geo,response,info)

    use ffdev_constraint_space, only: CV_SPACE, ffdev_space_init, ffdev_space_factor, ffdev_space_multipliers
    use ffdev_constraints, only: ffdev_constraints_eval
    use ffdev_hessian, only: ffdev_hessian_all
    use ffdev_restraints, only: ffdev_restraints_get_hessian
    use ffdev_gradient, only: ffdev_gradient_pgrad
    use ffdev_utils, only: vcross

    type(SIA_TYPE),intent(in)               :: sia
    type(TOPOLOGY)                          :: top
    type(GEOMETRY),intent(in)               :: geo
    real(DEVDP),allocatable,intent(out)     :: response(:,:)
    integer,intent(out)                     :: info
    ! --------------------------------------------
    type(CV_SPACE)                          :: space
    character(96)                           :: reason
    real(DEVDP),allocatable                 :: lambda(:)
    integer                                 :: rank
    type(GEOMETRY)                          :: tmp
    integer                                 :: i,j,k,n,m,nrigid,col,first
    real(DEVDP)                             :: center(3),axis(3),length,tol
    real(DEVDP),allocatable                 :: rst(:,:,:,:),h(:,:),rigid(:,:),v(:),e(:),work(:)
    real(DEVDP),allocatable                 :: mixed(:,:),rhs(:,:),modes(:,:)
    integer,allocatable                     :: iwork(:)
    ! --------------------------------------------------------------------------

    m = geo%natoms
    n = 3*m
    info = -1
    if( m < 2 ) return

    ! Evaluate constraints on a copy because evaluation updates the CV values.
    tmp%natoms = m
    tmp%crd => geo%crd
    rank = 0
    if( geo%nrst > 0 ) then
        allocate(rst(3,m,3,m))
        if( geo%exact_constraints ) then
            info = SIA_CONSTRAINT_FAILURE
            if( .not. associated(geo%rst) ) return
            if( size(geo%rst) < geo%nrst ) return
            tmp%nrst = geo%nrst
            allocate(tmp%rst(tmp%nrst),source=geo%rst(:tmp%nrst))
            call ffdev_space_init(space,n,[(1.0d0,i=1,tmp%nrst)])
            call ffdev_constraints_eval(tmp,space%c,space%jac,reason)
            deallocate(tmp%rst)
            tmp%nrst = 0
            if( reason /= '' ) return
            call ffdev_space_factor(space,reason)
            if( reason /= '' ) return
            rank = space%rank
        else
            call ffdev_restraints_get_hessian(geo,rst,info)
            if( info /= 0 ) return
        end if
    end if

    ! Keep energies, gradients and any stored normal modes of geo intact.
    allocate(tmp%grd(3,m),tmp%hess(3,m,3,m))
    call ffdev_hessian_all(top,tmp)
    h = reshape(tmp%hess,[n,n])
    deallocate(tmp%hess)

    ! Recover multipliers from the physical gradient for either optimizer.
    if( rank > 0 ) then
        allocate(lambda(geo%nrst))
        call ffdev_space_multipliers(space,reshape(tmp%grd,[n]),lambda)
        call ffdev_restraints_get_hessian(geo,rst,info,lambda)
    end if
    deallocate(tmp%grd)
    if( allocated(rst) ) then
        if( info /= 0 ) return
        h = h+reshape(rst,[n,n])
        deallocate(rst)
    end if

    ! Project out translations and rotations explicitly. A linear molecule
    ! has only two independent rotations. Residual gradients at a finite
    ! optimization tolerance can otherwise shift the rotational eigenvalues.
    allocate(rigid(n,6+rank),v(n))
    center = sum(geo%crd,dim=2)/m
    rigid = 0.0d0
    do i=1,3
        rigid(i:n:3,i) = 1.0d0/sqrt(real(m,DEVDP))
    end do
    nrigid = 3
    do i=1,3
        axis = 0.0d0
        axis(i) = 1.0d0
        do j=1,m
            v(3*j-2:3*j) = vcross(axis,geo%crd(:,j)-center)
        end do
        length = norm2(v)
        do j=1,nrigid
            v = v-dot_product(v,rigid(:,j))*rigid(:,j)
        end do
        if( norm2(v) <= sqrt(epsilon(length))*length ) cycle
        nrigid = nrigid+1
        rigid(:,nrigid) = v/norm2(v)
    end do
    ! Internal CV gradients are orthogonal to rigid motions. Project both
    ! sides of the Lagrangian Hessian onto the remaining tangent space.
    if( rank > 0 ) then
        if( nrigid+rank == n ) then
            allocate(response(n,size(sia%ids)),source=0.0d0)
            info = 0
            return
        end if
        rigid(:,nrigid+1:nrigid+rank) = space%u(:,:rank)
    end if
    do i=1,nrigid+rank
        v = matmul(h,rigid(:,i))
        do j=1,n
            h(:,j) = h(:,j)-v*rigid(j,i)
        end do
        v = matmul(transpose(h),rigid(:,i))
        do j=1,n
            h(:,j) = h(:,j)-rigid(:,i)*v(j)
        end do
    end do

    allocate(e(n),work(1+6*n+2*n*n),iwork(3+5*n))
    call dsyevd('V','L',n,h,n,e,work,size(work),iwork,size(iwork),info)
    if( info /= 0 ) then
        info = -2
        return
    end if
    deallocate(work,iwork)
    tol = sqrt(epsilon(1.0d0))*maxval(abs(e))
    if( e(1) < -tol ) then
        info = -3
        return
    end if
    first = count(e <= tol)+1
    if( first > n ) then
        info = -4
        return
    end if
    if( first > nrigid+rank+1 ) then
        write(DEV_OUT,'(a,i0)') '# Additional null modes excluded from geometry response = ',first-1-nrigid-rank
    end if

    ! Fold parameter identities before solving. Only independent columns
    ! are retained in the response shared by the geometry penalties.
    allocate(mixed(n,size(sia%column)),rhs(n,size(sia%ids)))
    call ffdev_gradient_pgrad(top,geo,mixed)
    rhs = 0.0d0
    do k=1,size(sia%column)
        col = sia%column(k)
        if( col > 0 ) rhs(:,col) = rhs(:,col)-mixed(:,k)
    end do
    allocate(modes(n-first+1,size(sia%ids)))
    modes = matmul(transpose(h(:,first:)),rhs)
    do k=1,size(sia%ids)
        modes(:,k) = modes(:,k)/e(first:)
    end do
    response = matmul(h(:,first:),modes)

end subroutine ffdev_sia_geometry_response

! ==============================================================================
! subroutine ffdev_sia_geometry_block
! Transform relaxed Cartesian derivatives to weighted observation rows.
! A phase used as an improper target also contributes a direct derivative.
! ==============================================================================

subroutine ffdev_sia_geometry_block(sia,response,jac,weight,iset,igeo,phase)

    type(SIA_TYPE),intent(inout)    :: sia
    real(DEVDP),intent(in)          :: response(:,:),jac(:,:),weight
    integer,intent(in)              :: iset,igeo
    integer,optional,intent(in)     :: phase(:)
    ! --------------------------------------------
    real(DEVDP),allocatable         :: block(:,:)
    integer                         :: i,col
    ! --------------------------------------------------------------------------

    allocate(block(size(jac,1),size(response,2)))
    block = matmul(jac,response)
    if( present(phase) ) then
        do i=1,size(phase)
            if( phase(i) <= 0 ) cycle
            col = sia%column(phase(i))
            if( col > 0 ) block(i,col) = block(i,col)-DEV_R2D
        end do
    end if
    call ffdev_sia_add_block(sia,sqrt(weight)*block,iset,igeo,folded=.true.)

end subroutine ffdev_sia_geometry_block

! ==============================================================================
! function ffdev_sia_parameter_label
! ==============================================================================

function ffdev_sia_parameter_label(id) result(label)

    use ffdev_parameters_dat, only: params,types
    use ffdev_parameters, only: ffdev_parameters_get_realm_name

    implicit none
    integer,intent(in)          :: id
    character(len(SIA_HEADER))  :: label
    ! -------------------------------------------
    integer                     :: atom(4),j
    character(4)                :: names(4)
    character(6)                :: identity
    ! --------------------------------------------------------------------------

    associate(p => params(id))
        identity = '  ----'
        if( p%identity > 0 ) write(identity,'(i6)') p%identity
        atom = [p%ti,p%tj,p%tk,p%tl]
        names = '--'
        do j=1,4
            if( atom(j) > 0 ) names(j) = types(atom(j))%name
        end do
        write(label,'(i6,1x,l2,1x,a6,1x,a11,4(1x,a4),1x,i3)') id,p%enabled,identity, &
            adjustl(ffdev_parameters_get_realm_name(p%realm)),adjustr(names),p%pn
    end associate

end function ffdev_sia_parameter_label

! ==============================================================================
! subroutine ffdev_sia_report
! Report weighted rows from sia under title, divided by sqrt(normalizer).
! print_matrix requests individual rows. summary receives the combined-analysis
! data, and method optionally describes the numerical differentiation scheme.
! ==============================================================================

subroutine ffdev_sia_report(sia,title,normalizer,print_matrix,summary,method)

    implicit none
    type(SIA_TYPE),intent(in)               :: sia
    character(*),intent(in)                 :: title
    real(DEVDP),intent(in)                  :: normalizer
    character(*),optional,intent(in)        :: method  ! numerical method for the report
    logical,optional,intent(in)             :: print_matrix
    type(SIA_BLOCK),optional,intent(out)    :: summary
    ! --------------------------------------------
    logical                                 :: show_matrix
    real(DEVDP),allocatable                 :: jac(:,:)
    integer                                 :: m,n,i
    character(len(SIA_HEADER)),allocatable  :: labels(:)
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(/,a)') '# =============================================================================='
    write(DEV_OUT,'(3a)')  '# ',trim(title),' sensitivity and identifiability analysis (SIA)'
    write(DEV_OUT,'(a)')   '# =============================================================================='
    if( sia%relaxed ) then
        write(DEV_OUT,'(a)') '# Optimized coordinates, including restraints. Overall penalty weight excluded.'
        write(DEV_OUT,'(a)') '# Mixed derivatives by central differences (h = 1e-5 Angstrom).'
        write(DEV_OUT,'(a)') '# Solvent parameter derivatives omitted.'
        write(DEV_OUT,'(a)') '# Hessian cutoff = sqrt(epsilon) times largest absolute eigenvalue.'
    else
        write(DEV_OUT,'(a)') '# Fixed coordinates, solvent derivatives omitted. Overall penalty weight excluded.'
    end if
    m = sia%nrows
    n = size(sia%ids)
    if( n == 0 ) then
        write(DEV_OUT,'(a)') '# SIA unavailable. No active independent parameters.'
        return
    end if
    if( sia%negative_weight ) then
        write(DEV_OUT,'(a)') '# SIA unavailable. Negative geometry weight.'
        return
    end if
    if( m == 0 .or. normalizer <= 0.0d0 ) then
        write(DEV_OUT,'(a)') '# SIA unavailable. No eligible observations with positive weight.'
        return
    end if

    if( present(method) ) then
        write(DEV_OUT,'(2a)') '# ',method
    else if( sia%numerical .and. .not. sia%relaxed ) then
        write(DEV_OUT,'(a)') '# Central coordinate differences (h = 1e-5 Angstrom). Projection noise cutoff = sqrt(epsilon).'
    end if
    ! LAPACK overwrites its input. Keep the unnormalized rows reusable.
    allocate(jac(m,n))
    jac = sia%jac(:m,:)
    write(DEV_OUT,'(a,i0,a,i0)') '# Sensitivity matrix rows = ',m,', columns = ',n
    allocate(labels(n))
    do i=1,n
        labels(i) = ffdev_sia_parameter_label(sia%ids(i))
    end do
    show_matrix = .false.
    if( present(print_matrix) ) show_matrix = print_matrix
    if( show_matrix ) then
        write(DEV_OUT,'(a)') '# Set  Geometry  Component  Weighted residual derivatives in column order'
        write(DEV_OUT,'(a24,*(1x,i16))') '# Global ID',sia%ids
        do i=1,m
            write(DEV_OUT,'(3i8,*(1x,es16.8))') sia%source(:,i),jac(i,:)/sqrt(normalizer)
        end do
    end if
    call ffdev_sia_diagnostics(jac,sia%ids,sia%numerical,summary,normalizer,labels)
    if( present(summary) ) then
        summary%name = title
        summary%mask = sia%source(:,:m)
        summary%relaxed = sia%relaxed
        call move_alloc(labels,summary%labels)
    end if

end subroutine ffdev_sia_report

! ==============================================================================

end module ffdev_sia_core
