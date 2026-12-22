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

module ffdev_err_geometry_sia

use ffdev_constants
use ffdev_variables, only: DEV_OUT
use ffdev_errors_dat, only: ErrorFceType
use ffdev_sia_dat, only: SIA_TYPE, sia_cache
use ffdev_sia_core, only: SIA_EXACT_CONSTRAINTS
use ffdev_sia_core, only: ffdev_sia_init, ffdev_sia_report, ffdev_sia_geometry_response, ffdev_sia_geometry_block

implicit none
private
public :: ffdev_err_geometry_sia_summary
integer,parameter,public :: SIA_BONDS=1, SIA_ANGLES=2, SIA_DIHEDRALS=3, SIA_IMPROPERS=4, SIA_RMSD=5, SIA_NBDISTS=6

contains

! ==============================================================================
! subroutine ffdev_err_geometry_sia_summary
! All geometry penalties in a report share the same relaxed coordinates.
! Each penalty selects and normalizes its own residuals.
! ==============================================================================

subroutine ffdev_err_geometry_sia_summary(err_item,observable,bweight,lock,mw,alpha,position)

    use ffdev_targetset_dat, only: sets,nsets,TOPOLOGY,GEOMETRY
    use ffdev_geometry, only: ffdev_geometry_get_length
    use ffdev_geometry_utils, only: ffdev_geometry_utils_get_rmsd
    use ffdev_jacobian, only: ffdev_jacobian_bond, ffdev_jacobian_angle, ffdev_jacobian_dihedral

    class(ErrorFceType)             :: err_item
    integer,intent(in)              :: observable
    logical,optional,intent(in)     :: bweight,lock,mw
    real(DEVDP),optional,intent(in) :: alpha,position
    ! --------------------------------------------
    type(SIA_TYPE)                  :: sia
    integer,parameter               :: batch = 128
    integer                         :: i,j,n,rows,first,previous,excluded
    integer,allocatable             :: phase(:),component(:)
    real(DEVDP),allocatable         :: jac(:,:)
    real(DEVDP)                     :: w,totw,denom
    logical                         :: boltzmann,local_cache
    ! --------------------------------------------------------------------------

    call ffdev_sia_init(sia)
    sia%relaxed = .true.
    sia%numerical = .true.
    boltzmann = .false.
    if( present(bweight) ) boltzmann = bweight
    local_cache = .not. allocated(sia_cache)
    if( local_cache ) allocate(sia_cache(nsets))
    excluded = 0
    totw = 0.0d0
    do i=1,nsets
        if( size(sia%ids) == 0 ) exit
        associate(top => sets(i)%top)
            select case(observable)
                case(SIA_BONDS)
                    n = top%nbonds
                case(SIA_ANGLES)
                    n = top%nangles
                case(SIA_DIHEDRALS)
                    n = top%ndihedrals
                case(SIA_IMPROPERS)
                    n = top%nimpropers
                case(SIA_RMSD)
                    n = 1
                case(SIA_NBDISTS)
                    if( top%nfragments <= 1 ) cycle
                    n = top%nb_size
            end select
            if( n == 0 ) cycle
            if( .not. allocated(sia_cache(i)%geo) ) allocate(sia_cache(i)%geo(sets(i)%ngeos))
            allocate(jac(3*top%natoms,min(n,batch)),phase(min(n,batch)),component(min(n,batch)))
            do j=1,sets(i)%ngeos
                associate(g => sets(i)%geo(j),cached => sia_cache(i)%geo(j))
                    if( .not. g%trg_crd_optimized .or. g%trg_crd_optfailed ) cycle
                    if( observable == SIA_RMSD .and. .not. g%trg_crd_loaded ) cycle
                    if( g%exact_constraints .and. g%nrst > 0 ) then
                        if( cached%info /= SIA_EXACT_CONSTRAINTS ) call get_response()
                        excluded = excluded + 1
                        cycle
                    end if
                    w = g%weight
                    if( boltzmann .and. .not. sets(i)%isref ) then
                        w = w*exp(-g%trg_energy/(DEV_Rgas*sets(i)%temperature))
                        if( sets(i)%wset ) w = 1.0d0
                    end if

                    ! Bound the Cartesian workspace even for all interfragment pairs.
                    do first=1,n,batch
                        call observation_rows(top,g,first)
                        if( rows == 0 ) cycle
                        if( w < 0.0d0 ) sia%negative_weight = .true.
                        if( w <= 0.0d0 ) then
                            totw = totw+denom
                            cycle
                        end if

                        if( .not. allocated(cached%dxdp) .and. cached%info == 0 ) call get_response()
                        if( cached%info /= 0 ) exit
                        previous = sia%nrows
                        call ffdev_sia_geometry_block(sia,cached%dxdp,transpose(jac(:,:rows)),w,i,j,phase(:rows))
                        sia%source(3,previous+1:sia%nrows) = component(:rows)
                        totw = totw+denom
                    end do
                end associate
            end do
            deallocate(jac,phase,component)
        end associate
    end do
    if( local_cache ) deallocate(sia_cache)
    if( excluded > 0 ) then
        write(DEV_OUT,'(a,i0,a,i0)') '# Geometry SIA excludes exact constraints. Geometries excluded: ',excluded, &
                                      ', retained rows: ',sia%nrows
    end if
    call ffdev_sia_report(sia,trim(err_item%Title),totw,err_item%PrintSIAMatrix,err_item%SIAInfo)

contains

    ! ==========================================================================
    ! subroutine observation_rows
    ! Match the units, filters and normalization of the selected penalty.
    ! ==========================================================================

    subroutine observation_rows(top,g,first)

        type(TOPOLOGY)  :: top
        type(GEOMETRY)  :: g
        integer         :: first
        ! --------------------------------------------
        integer         :: q,ai,aj
        real(DEVDP)     :: sw,dt,rmsd
        ! ----------------------------------------------------------------------

        ! One column per observable in the order of the topology.
        jac = 0.0d0
        phase = 0
        rows = 0
        denom = 0.0d0
        do q=first,min(n,first+batch-1)
            select case(observable)
                case(SIA_BONDS)
                    associate(b => top%bonds(q))
                        if( err_item%OnlyFFOpt .and. .not. top%bond_types(b%bt)%ffoptactive ) cycle
                        call ffdev_jacobian_bond(g%crd,b%ai,b%aj,jac(:,rows+1))
                    end associate
                case(SIA_ANGLES)
                    associate(a => top%angles(q))
                        if( err_item%OnlyFFOpt .and. .not. top%angle_types(a%at)%ffoptactive ) cycle
                        call ffdev_jacobian_angle(g%crd,a%ai,a%aj,a%ak,jac(:,rows+1))
                    end associate
                case(SIA_DIHEDRALS)
                    associate(d => top%dihedrals(q))
                        if( err_item%OnlyFFOpt .and. .not. top%dihedral_types(d%dt)%ffoptactive ) cycle
                        call ffdev_jacobian_dihedral(g%crd,d%ai,d%aj,d%ak,d%al,jac(:,rows+1))
                    end associate
                case(SIA_IMPROPERS)
                    associate(d => top%impropers(q))
                        if( err_item%OnlyFFOpt .and. .not. top%improper_types(d%dt)%ffoptactive ) cycle
                        call ffdev_jacobian_dihedral(g%crd,d%ai,d%aj,d%ak,d%al,jac(:,rows+1))
                        if( lock ) phase(rows+1) = top%improper_types(d%dt)%prm_g
                    end associate
                case(SIA_RMSD)
                    rmsd = ffdev_geometry_utils_get_rmsd(g%natoms,g%z,g%trg_crd,g%crd,mw,jac(:,1))
                    if( rmsd <= sqrt(epsilon(rmsd)) ) then
                        write(DEV_OUT,'(a,2i6)') '# Undefined RMSD derivative at zero, set/geometry ',i,j
                        cycle
                    end if
                    denom = 1.0d0
                case(SIA_NBDISTS)
                    ai = top%nb_list(q)%ai
                    aj = top%nb_list(q)%aj
                    if( top%atoms(ai)%frgid == top%atoms(aj)%frgid ) cycle
                    dt = ffdev_geometry_get_length(g%trg_crd,ai,aj)
                    sw = 1.0d0/(1.0d0+exp(alpha*(dt-position)))
                    call ffdev_jacobian_bond(g%crd,ai,aj,jac(:,rows+1))
                    jac(:,rows+1) = sqrt(sw)*jac(:,rows+1)
                    denom = denom+sw
            end select
            rows = rows+1
            component(rows) = q
        end do
        if( rows == 0 ) return
        select case(observable)
            case(SIA_ANGLES,SIA_DIHEDRALS,SIA_IMPROPERS)
                jac(:,:rows) = DEV_R2D*jac(:,:rows)
        end select
        if( observable /= SIA_RMSD .and. observable /= SIA_NBDISTS ) denom = w*rows

    end subroutine observation_rows

    ! ==========================================================================
    ! subroutine get_response
    ! Cache both successes and exclusions for the duration of this report.
    ! ==========================================================================

    subroutine get_response()

        associate(top => sets(i)%top,g => sets(i)%geo(j),cached => sia_cache(i)%geo(j))
            call ffdev_sia_geometry_response(sia,top,g,cached%dxdp,cached%info)
            select case(cached%info)
                case(SIA_EXACT_CONSTRAINTS)
                    write(DEV_OUT,'(a,2i6)') '# Exact constraint response unavailable, skipping set/geometry ',i,j
                case(-4)
                    write(DEV_OUT,'(a,2i6)') '# No positive Hessian modes, skipping set/geometry ',i,j
                case(-3)
                    write(DEV_OUT,'(a,2i6)') '# Negative Hessian mode, skipping set/geometry ',i,j
                case(-2:-1)
                    write(DEV_OUT,'(a,2i6)') '# Hessian unavailable, skipping set/geometry ',i,j
                case(1:)
                    write(DEV_OUT,'(a,3i6)') '# Undefined restraint, skipping set/geometry/restraint ',i,j,cached%info
            end select
        end associate

    end subroutine get_response

end subroutine ffdev_err_geometry_sia_summary

! ==============================================================================

end module ffdev_err_geometry_sia
