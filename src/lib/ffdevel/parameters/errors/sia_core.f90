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

use ffdev_sia_dat, only: SIA_TYPE, SIA_BLOCK
use ffdev_sia_analysis, only: ffdev_sia_diagnostics
use ffdev_constants
use ffdev_variables, only: DEV_OUT
use ffdev_topology_dat, only: TOPOLOGY
use ffdev_geometry_dat, only: GEOMETRY

implicit none
private
public :: ffdev_sia_init, ffdev_sia_add_block, ffdev_sia_report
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

subroutine ffdev_sia_add_block(sia,block,iset,igeo)

    type(SIA_TYPE),intent(inout)    :: sia
    real(DEVDP),intent(in)          :: block(:,:)
    integer,intent(in)              :: iset,igeo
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
    sia%jac(first:last,:) = 0.0d0
    do k=1,size(sia%column)
        col = sia%column(k)
        if( col > 0 ) sia%jac(first:last,col) = sia%jac(first:last,col)+block(:,k)
    end do
    sia%nrows = last

end subroutine ffdev_sia_add_block

! ==============================================================================
! subroutine ffdev_sia_gradient_block
! The CV transformation is constant at fixed geometry. For ZeroGrad remove
! the constrained span. For CVpGrad apply the Cartesian or generalized map.
! ==============================================================================

subroutine ffdev_sia_gradient_block(sia,top,geo,iset,igeo,denom,basis,transform)

    use ffdev_gradient, only: ffdev_gradient_pgrad
    
    type(SIA_TYPE),intent(inout)    :: sia
    type(TOPOLOGY)                  :: top
    type(GEOMETRY),intent(in)       :: geo
    integer,intent(in)              :: iset,igeo,denom
    real(DEVDP),optional,intent(in) :: basis(:,:),transform(:,:)
    ! --------------------------------------------
    real(DEVDP),allocatable         :: mixed(:,:),projected(:,:)
    real(DEVDP)                     :: cutoff
    integer                         :: k
    ! --------------------------------------------------------------------------

    sia%numerical = .true.
    if( geo%weight < 0.0d0 ) sia%negative_weight = .true.
    if( sia%negative_weight .or. geo%weight == 0.0d0 .or. size(sia%ids) == 0 ) return
    allocate(mixed(3*geo%natoms,size(sia%column)))
    call ffdev_gradient_pgrad(top,geo,mixed)
    mixed = mixed*sqrt(geo%weight/denom)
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
! subroutine ffdev_sia_report
! ==============================================================================

subroutine ffdev_sia_report(sia,title,normalizer,print_matrix,summary)

    use ffdev_parameters_dat, only: params
    use ffdev_parameters, only: ffdev_parameters_get_realm_name
    
    type(SIA_TYPE),intent(in)               :: sia
    character(*),intent(in)                 :: title
    real(DEVDP),intent(in)                  :: normalizer
    logical,optional,intent(in)             :: print_matrix
    type(SIA_BLOCK),optional,intent(out)    :: summary
    ! --------------------------------------------
    logical                                 :: show_matrix
    real(DEVDP),allocatable                 :: jac(:,:)
    integer                                 :: m,n,i,k
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(/,3a)') '# ',trim(title),' sensitivity and identifiability analysis (SIA)'
    write(DEV_OUT,'(a)') '# Fixed coordinates, solvent derivatives omitted. Overall penalty weight excluded.'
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

    if( sia%numerical ) then
        write(DEV_OUT,'(a)') '# Central coordinate differences (h = 1e-5 Angstrom). Projection noise cutoff = sqrt(epsilon).'
    end if
    ! LAPACK overwrites its input. Keep the unnormalized rows reusable.
    allocate(jac(m,n))
    jac = sia%jac(:m,:)/sqrt(normalizer)
    write(DEV_OUT,'(a,i0,a,i0)') '# Sensitivity matrix rows = ',m,', columns = ',n
    write(DEV_OUT,'(a)') '# Column  Global ID  Realm  Term'
    do i=1,n
        k = sia%ids(i)
        write(DEV_OUT,'(2i10,1x,a,1x,i0)') i,k,trim(ffdev_parameters_get_realm_name(params(k)%realm)),params(k)%pn
    end do
    show_matrix = .false.
    if( present(print_matrix) ) show_matrix = print_matrix
    if( show_matrix ) then
        write(DEV_OUT,'(a)') '# Set  Geometry  Component  Weighted residual derivatives in column order'
        do i=1,m
            write(DEV_OUT,'(3i8,*(1x,es16.8))') sia%source(:,i),jac(i,:)
        end do
    end if
    call ffdev_sia_diagnostics(jac,sia%ids,sia%numerical,summary)
    if( present(summary) ) then
        summary%name = title
        allocate(summary%labels(n))
        do i=1,n
            k = sia%ids(i)
            summary%labels(i) = trim(ffdev_parameters_get_realm_name(params(k)%realm))
            if( params(k)%pn > 0 ) write(summary%labels(i),'(a," n=",i0)') &
                trim(ffdev_parameters_get_realm_name(params(k)%realm)),params(k)%pn
        end do
    end if

end subroutine ffdev_sia_report

! ==============================================================================

end module ffdev_sia_core
