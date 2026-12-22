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

module ffdev_hessian_utils

use ffdev_geometry_dat
use ffdev_constants
use ffdev_variables

contains

! ==============================================================================
! subroutine ffdev_hessian_allocate
! ==============================================================================

subroutine ffdev_hessian_allocate(geo)

    use ffdev_geometry
    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: alloc_stat
    ! --------------------------------------------------------------------------

    if( geo%natoms .le. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Number of atoms has to be greater than zero for hessian!')
    end if

    allocate(geo%hess(3,geo%natoms,3,geo%natoms), stat = alloc_stat)
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate array for hessian!')
    end if

    geo%hess(:,:,:,:) = 0.0d0

end subroutine ffdev_hessian_allocate

! ==============================================================================
! subroutine ffdev_hessian_allocate_ihess
! ==============================================================================

subroutine ffdev_hessian_allocate_trg_ihess(top,geo)

    use ffdev_geometry
    use ffdev_utils
    use ffdev_topology

    implicit none
    type(TOPOLOGY)  :: top
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: alloc_stat
    ! --------------------------------------------------------------------------

    if( top%nbonds .gt. 0 ) then
        allocate(geo%trg_ihess_bonds(top%nbonds), stat = alloc_stat)
        if( alloc_stat .ne. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate array trg_ihess_bonds for hessian!')
        end if
        geo%trg_ihess_bonds = 0.0d0
    end if

    if( top%nangles .gt. 0 ) then
        allocate(geo%trg_ihess_angles(top%nangles), stat = alloc_stat)
        if( alloc_stat .ne. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate array trg_ihess_angles for hessian!')
        end if
        geo%trg_ihess_angles = 0.0d0
    end if

end subroutine ffdev_hessian_allocate_trg_ihess

!===============================================================================
! logical function ffdev_hessian_test(geo1,geo2,alarm_treshold)
!===============================================================================

logical function ffdev_hessian_test(geo1,geo2,alarm_treshold)

    implicit none
    type(GEOMETRY)  :: geo1
    type(GEOMETRY)  :: geo2
    real(DEVDP)     :: alarm_treshold
    ! ------------------------------
    integer         :: i,j,k,l
    !---------------------------------------------------------------------------

    ffdev_hessian_test = .true.

    if( geo1%natoms .ne. geo2%natoms ) then
        ffdev_hessian_test = .false.
        return
    end if

    do i=1,geo1%natoms
        do j=1,3
            do k=1,geo1%natoms
                do l=1,3
                    if( abs(geo1%hess(j,i,l,k) - geo2%hess(j,i,l,k)) .gt. alarm_treshold ) then
                        ffdev_hessian_test = .false.
                        return
                    end if
                end do
            end do
        end do
    end do

end function ffdev_hessian_test

! ==============================================================================
! subroutine ffdev_hessian_print
! ==============================================================================

subroutine ffdev_hessian_print(fout,geo)

    use ffdev_topology
    use ffdev_geometry

    implicit none
    integer         :: fout
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: i,k,l
    ! --------------------------------------------------------------------------

    write(DEV_OUT,5) geo%natoms
    do i=1,geo%natoms
        write(DEV_OUT,10)
        write(DEV_OUT,20)
        do k=1,geo%natoms
            do l=1,3
                write(fout,30) k, char(119+l), i, geo%hess(l,k,1,i), geo%hess(l,k,2,i), geo%hess(l,k,3,i)
            end do
        end do
        if( i .ne. geo%natoms ) write(DEV_OUT,*)
    end do

 5 format('# FFDEVEL HESS ',I8)
10 format('# Idx  C   Idx          Hx                Hy                Hz       ')
20 format('# ---- - ------ ----------------- ----------------- -----------------')
30 format(I6,1X,A1,1X,I6,1X,F17.8,1X,F17.8,1X,F17.8)

end subroutine ffdev_hessian_print

! ==============================================================================
! subroutine ffdev_hessian_allocate_freq
! ==============================================================================

subroutine ffdev_hessian_allocate_freq(geo)

    use ffdev_geometry
    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: alloc_stat
    ! --------------------------------------------------------------------------

    if( associated(geo%nmodes) ) return     ! already allocated

    if( geo%natoms .le. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Number of atoms has to be greater than zero for frequencies!')
    end if

    allocate(geo%freq(3*geo%natoms), geo%nmodes(3,geo%natoms,3,geo%natoms), stat = alloc_stat)
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate arrays for frequencies!')
    end if

    geo%freq(:) = 0.0d0
    geo%nmodes(:,:,:,:) = 0.0d0

end subroutine ffdev_hessian_allocate_freq

! ==============================================================================
! subroutine ffdev_hessian_allocate_trg_hess
! ==============================================================================

subroutine ffdev_hessian_allocate_trg_hess(geo)

    use ffdev_geometry
    use ffdev_utils

    use ffdev_geometry
    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: alloc_stat
    ! --------------------------------------------------------------------------

    if( geo%natoms .le. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Number of atoms has to be greater than zero for hessian!')
    end if

    allocate(geo%trg_hess(3,geo%natoms,3,geo%natoms), stat = alloc_stat)
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate array for hessian!')
    end if

    geo%trg_hess(:,:,:,:) = 0.0d0

end subroutine ffdev_hessian_allocate_trg_hess

! ==============================================================================
! subroutine ffdev_hessian_print_freqs
! ==============================================================================

subroutine ffdev_hessian_print_freqs(fout,geo)

    use ffdev_topology
    use ffdev_geometry

    implicit none
    integer         :: fout
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: i,j,k,l,m,r,h
    ! --------------------------------------------------------------------------

    write(fout,5) geo%natoms
    m = 0
    do while( m .lt. 3*geo%natoms )

        r = 3*geo%natoms - m
        if( r .gt. 6 ) r = 6

        if( m .ge. 6 ) write(fout,*)

        write(fout,10,ADVANCE='NO')
        do h=1,r
            write(fout,60,ADVANCE='NO') m+h
        end do
        write(fout,*)

        write(fout,20,ADVANCE='NO')
        do h=1,r
            write(fout,50,ADVANCE='NO') geo%freq(m+h)
        end do
        write(fout,*)

        write(fout,30)

        do k=1,geo%natoms
            do l=1,3
                write(fout,40,ADVANCE='NO') k, char(119+l)
                do h=1,r
                    i = (m+h-1) / 3 + 1
                    j = mod(m+h-1,3) + 1
                    write(fout,50,ADVANCE='NO') geo%nmodes(l,k,j,i)
                end do
                write(fout,*)
            end do
        end do
        m = m + r
    end do

 5 format('# FFDEVEL VIBS ',I8)
10 format('# Mode  ')
20 format('# Freq  ')
30 format('# ---- - ----------- ----------- ----------- ----------- ----------- -----------')
40 format(I6,1X,A1)
50 format(1X,F11.4)
60 format(3X,I6,3X)

end subroutine ffdev_hessian_print_freqs

! ==============================================================================
! subroutine ffdev_hessian_print_freqs_lin
! ==============================================================================

subroutine ffdev_hessian_print_freqs_lin(fout,geo)

    use ffdev_topology
    use ffdev_geometry

    implicit none
    integer         :: fout
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: i
    ! --------------------------------------------------------------------------

    write(fout,10) 3*geo%natoms
    write(fout,20)
    write(fout,30)

    do i=1, 3*geo%natoms
        write(fout,40) i,geo%freq(i)
    end do

10 format('# FFDEVEL VIBSONLY ',I8)
20 format('# Mode    Freq   ')
30 format('# ---- ----------')
40 format(I6,1X,F10.4)

end subroutine ffdev_hessian_print_freqs_lin

! ==============================================================================
! subroutine ffdev_hessian_calc_freqs
! ==============================================================================

subroutine ffdev_hessian_calc_freqs(geo)

    use ffdev_topology
    use ffdev_geometry
    use smf_periodic_table_dat
    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer                 :: i,j,k,l,info,lwork,alloc_stat
    real(DEVDP)             :: m1,m2,tmp(1),v,s
    real(DEVDP),allocatable :: work(:)
    ! --------------------------------------------------------------------------

    ! keep hessian as it is

    ! update hessian matrix by atom masses
    do i=1,geo%natoms
        m1 = sqrt(1.0d0 / pt_masses(geo%z(i)))
        do j=1,3
            do k=1,geo%natoms
                m2 = sqrt(1.0d0 / pt_masses(geo%z(k)))
                do l=1,3
                    geo%nmodes(j,i,l,k) =  geo%hess(j,i,l,k)*m1*m2
                end do
            end do
        end do
    end do

    ! get optimal work size
    lwork = -1
    call dsyev('V','L',geo%natoms*3, geo%nmodes, geo%natoms*3, geo%freq, tmp, lwork, info)
    lwork = INT(tmp(1))

    ! allocate data
    allocate(work(lwork), stat = alloc_stat)
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate array for force matrix diagonalization!')
    end if

    ! diagonalize matrix
    call dsyev('V','L',geo%natoms*3, geo%nmodes, geo%natoms*3, geo%freq, work, lwork, info)

    if( info .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Force matrix diagonalization failed!')
    end if

    deallocate(work)

    ! convert to frequencies
    do i=1,3*geo%natoms
        v = geo%freq(i)
        s = 1.0
        if( v .lt. 0.0 ) then
            s = -1.0
            v = abs(v)
        end if
        v = sqrt(v)*s
        geo%freq(i) = v*108.596538771 ! TODO - better number
    end do

end subroutine ffdev_hessian_calc_freqs

! ==============================================================================
! subroutine ffdev_hessian_calc_trg_ihess
! ==============================================================================

subroutine ffdev_hessian_calc_trg_ihess(top,geo)

    use ffdev_geometry
    use ffdev_utils
    use ffdev_topology
    use ffdev_jacobian

    implicit none
    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo
    ! --------------------------------------------
    integer                 :: alloc_stat, n, i, m
    real(DEVDP),allocatable :: jac(:,:), ijac(:,:), ihess(:,:)
    ! --------------------------------------------------------------------------

    if( geo%natoms .le. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Number of atoms has to be greater than zero for ffdev_hessian_calc_trg_ihess!')
    end if

    m = top%natoms * 3
    n = top%nbonds + top%nangles + top%ndihedrals

    if( n .le. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1, &
             'Number of bonds+angles+dihedrals has to be greater than zero for ffdev_hessian_calc_trg_ihess!')
    end if

    ! DEBUG: write(*,*) 'm = ', m, ', n = ', n

    allocate(ihess(n,n), jac(m,n), ijac(n,m) , stat = alloc_stat)
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate array for ffdev_hessian_calc_trg_ihess!')
    end if

    if( associated(geo%trg_ihess_bonds) ) then
        geo%trg_ihess_bonds(:) = 0.0d0
    end if
    if( associated(geo%trg_ihess_angles) ) then
        geo%trg_ihess_angles(:) = 0.0d0
    end if

    ihess(:,:) = 0.0d0
    jac(:,:) = 0.0d0
    ijac(:,:) = 0.0d0

    ! calculate jacobian
    call ffdev_jacobian_calc_all(top,geo%trg_crd,jac)
    call ffdev_jacobian_inverse(jac,ijac)
    call ffdev_jacobian_get_ihess(ijac,geo%trg_hess,ihess)

    ! copy results to geo%trg_ihess_bonds and geo%trg_ihess_angles, only diagonal items
    do i=1,top%nbonds
        if( associated(geo%trg_ihess_bonds) ) geo%trg_ihess_bonds(i) = ihess(i,i)
    end do
    do i=1,top%nangles
        if( associated(geo%trg_ihess_angles) ) geo%trg_ihess_angles(i) = ihess(i+top%nbonds,i+top%nbonds)
    end do

  !  write(*,*) ihess

    ! release working arrays
    deallocate(ijac,jac,ihess)

end subroutine ffdev_hessian_calc_trg_ihess

! ==============================================================================
! subroutine ffdev_hessian_calc_ihess
! ==============================================================================

subroutine ffdev_hessian_calc_ihess(top,geo)

    use ffdev_geometry
    use ffdev_utils
    use ffdev_topology
    use ffdev_jacobian

    implicit none
    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo
    ! --------------------------------------------
    integer                 :: alloc_stat, n, i, m
    real(DEVDP),allocatable :: jac(:,:), ijac(:,:), ihess(:,:)
    ! --------------------------------------------------------------------------

    if( geo%natoms .le. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Number of atoms has to be greater than zero for ffdev_hessian_calc_ihess!')
    end if

    m = top%natoms * 3
    n = top%nbonds + top%nangles + top%ndihedrals

    if( n .le. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1, &
             'Number of bonds+angles+dihedrals has to be greater than zero for ffdev_hessian_calc_ihess!')
    end if

    ! DEBUG: write(*,*) 'm = ', m, ', n = ', n

    allocate(ihess(n,n), jac(m,n), ijac(n,m) , stat = alloc_stat)
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate array for ffdev_hessian_calc_ihess!')
    end if

    if( top%nbonds > 0 .and. .not. associated(geo%ihess_bonds) ) then
        allocate(geo%ihess_bonds(top%nbonds), stat = alloc_stat)
        if( alloc_stat /= 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate array ihess_bonds for hessian!')
        end if
    end if
    if( top%nangles > 0 .and. .not. associated(geo%ihess_angles) ) then
        allocate(geo%ihess_angles(top%nangles), stat = alloc_stat)
        if( alloc_stat /= 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate array ihess_angles for hessian!')
        end if
    end if

    ihess(:,:) = 0.0d0
    jac(:,:) = 0.0d0
    ijac(:,:) = 0.0d0

    ! calculate jacobian
    call ffdev_jacobian_calc_all(top,geo%crd,jac)
    call ffdev_jacobian_inverse(jac,ijac)
    call ffdev_jacobian_get_ihess(ijac,geo%hess,ihess)

    ! copy results to geo%ihess_bonds and geo%ihess_angles, only diagonal items
    do i=1,top%nbonds
        if( associated(geo%ihess_bonds) ) geo%ihess_bonds(i) = ihess(i,i)
    end do
    do i=1,top%nangles
        if( associated(geo%ihess_angles) ) geo%ihess_angles(i) = ihess(i+top%nbonds,i+top%nbonds)
    end do

  !  write(*,*) ihess

    ! release working arrays
    deallocate(ijac,jac,ihess)

end subroutine ffdev_hessian_calc_ihess

! ==============================================================================
! subroutine ffdev_hessian_project_parts
! ==============================================================================

subroutine ffdev_hessian_project_parts(top,geo)

    use ffdev_geometry
    use ffdev_topology
    use ffdev_hessian
    use ffdev_jacobian

    implicit none
    type(TOPOLOGY)          :: top
    type(GEOMETRY)          :: geo
    ! -------------------------------------------
    type(GEOMETRY)          :: work
    integer                 :: m,n,i,c
    real(DEVDP),allocatable :: parts(:,:,:,:,:),jac(:,:),ijac(:,:),ihess(:,:)
    ! --------------------------------------------------------------------------

    ! The driver resets energies, restraints and derivatives. Own all scratch arrays.
    call ffdev_geometry_init(work)
    work%natoms = top%natoms
    allocate(work%crd(3,top%natoms),work%grd(3,top%natoms))
    work%crd = geo%crd
    call ffdev_hessian_allocate(work)
    call ffdev_hessian_all(top,work,parts=parts)
    call ffdev_geometry_destroy(work)

    m = 3*top%natoms
    n = top%nbonds + top%nangles + top%ndihedrals
    allocate(jac(m,n),ijac(n,m),ihess(n,n))
    allocate(geo%ihess_parts(top%nbonds+top%nangles,HC_COUNT))
    jac = 0.0d0
    ijac = 0.0d0
    call ffdev_jacobian_calc_all(top,geo%crd,jac)
    call ffdev_jacobian_inverse(jac,ijac)
    do c=1,HC_COUNT
        ihess = 0.0d0
        call ffdev_jacobian_get_ihess(ijac,parts(:,:,:,:,c),ihess)
        do i=1,top%nbonds+top%nangles
            geo%ihess_parts(i,c) = ihess(i,i)
        end do
    end do

end subroutine ffdev_hessian_project_parts

! ==============================================================================
! subroutine ffdev_hessian_print_parts
! ==============================================================================

subroutine ffdev_hessian_print_parts(top,geo,onlyffopt,angles)

    use ffdev_topology

    implicit none
    type(TOPOLOGY)  :: top
    type(GEOMETRY)  :: geo
    logical         :: onlyffopt,angles
    ! -------------------------------------------
    integer         :: i,j,t,row,atoms(3),nids,nrows
    real(DEVDP)     :: target,model,k,total
    integer,parameter :: ncols = HC_COUNT + 5
    ! --------------------------------------------------------------------------

    if( .not. allocated(geo%ihess_parts) ) call ffdev_hessian_project_parts(top,geo)

    if( angles ) then
        write(DEV_OUT,'(/,a)') '# Angle Hii decomposition'
        nids = 3
        nrows = top%nangles
    else
        write(DEV_OUT,'(/,a)') '# Bond Hii decomposition'
        nids = 2
        nrows = top%nbonds
    end if
    write(DEV_OUT,'(4a)') '# ---------------------------',repeat(' = -----------------------------',nids-1), &
                           ' ',repeat('-',10*ncols-1)
    write(DEV_OUT,'(2a)',advance='no') '# Indx Name Type  RIdx  RName',repeat('    Indx  Name Type  RIdx  RName',nids-1)
    write(DEV_OUT,'(*(1x,a9))') 'Hii(QM)','Hii(MM)','K(FF)',(trim(HC_LABEL(j)),j=1,HC_COUNT),'Sum','Diff'
    write(DEV_OUT,'(3a)') '# ---- ---- ---- ------ -----',repeat(' = ------ ---- ---- ------ -----',nids-1), &
                           repeat(' ---------',ncols)

    do i=1,nrows
        if( angles ) then
            t = top%angles(i)%at
            if( onlyffopt .and. .not. top%angle_types(t)%ffoptactive ) cycle
            atoms = [top%angles(i)%ai,top%angles(i)%aj,top%angles(i)%ak]
            row = top%nbonds + i
            target = geo%trg_ihess_angles(i)
            model = geo%ihess_angles(i)
            k = top%angle_types(t)%k
        else
            t = top%bonds(i)%bt
            if( onlyffopt .and. .not. top%bond_types(t)%ffoptactive ) cycle
            atoms(1:2) = [top%bonds(i)%ai,top%bonds(i)%aj]
            row = i
            target = geo%trg_ihess_bonds(i)
            model = geo%ihess_bonds(i)
            k = top%bond_types(t)%k
        end if

        do j=1,nids
            associate(atom => top%atoms(atoms(j)))
                if( j > 1 ) write(DEV_OUT,'(a)',advance='no') '   '
                write(DEV_OUT,'(i6,1x,a4,1x,a4,1x,i6,1x,a5)',advance='no') atoms(j),atom%name, &
                    top%atom_types(atom%typeid)%name,atom%residx,atom%resname
            end associate
        end do
        total = sum(geo%ihess_parts(row,:))
        write(DEV_OUT,'(*(:,1x,f9.2))',advance='no') target,model,k,geo%ihess_parts(row,:),total
        write(DEV_OUT,'(1x,es9.2)') total-model
        if( abs(total-model) > 1.0d-8*(1.0d0+sum(abs(geo%ihess_parts(row,:)))) ) then
            write(DEV_OUT,'(a,i0)') '# WARNING: Hii decomposition mismatch at internal coordinate ',row
        end if
    end do

end subroutine ffdev_hessian_print_parts

! ==============================================================================
! subroutine ffdev_hessian_print_trg_ihess_bonds
! ==============================================================================

subroutine ffdev_hessian_print_trg_ihess_bonds(top,geo,onlyffopt)

    use ffdev_topology
    use ffdev_geometry

    implicit none
    type(TOPOLOGY)  :: top
    type(GEOMETRY)  :: geo
    logical         :: onlyffopt
    ! --------------------------------------------
    integer         :: i,ai,aj,bt,nreported
    real(DEVDP)     :: target_k,model_k,diff
    real(DEVDP)     :: serr,lerr,aerr,rmse
    ! --------------------------------------------------------------------------

    if( top%nbonds .le. 0 ) return ! no data - exit

    write(DEV_OUT,*)
    write(DEV_OUT,100)
    write(DEV_OUT,110)
    write(DEV_OUT,120)
    write(DEV_OUT,130)

    nreported = 0
    serr = 0.0d0
    lerr = 0.0d0
    aerr = 0.0d0
    rmse = 0.0d0

    do i=1,top%nbonds
        ai = top%bonds(i)%ai
        aj = top%bonds(i)%aj
        bt = top%bonds(i)%bt

        if( onlyffopt ) then
            if( .not. top%bond_types(bt)%ffoptactive ) cycle
        end if

        target_k = geo%trg_ihess_bonds(i)
        model_k = geo%ihess_bonds(i)
        diff = model_k - target_k
        nreported = nreported + 1
        write(DEV_OUT,140) ai, top%atoms(ai)%name, top%atom_types(top%atoms(ai)%typeid)%name, &
                            top%atoms(ai)%residx, top%atoms(ai)%resname, &
                            aj, top%atoms(aj)%name, top%atom_types(top%atoms(aj)%typeid)%name, &
                            top%atoms(aj)%residx, top%atoms(aj)%resname, &
                            target_k,model_k,diff
        if( nreported == 1 ) serr = abs(diff)
        serr = min(serr,abs(diff))
        lerr = max(lerr,abs(diff))
        aerr = aerr + abs(diff)
        rmse = rmse + diff**2
    end do

    if( nreported > 0 ) then
        aerr = aerr / nreported
        rmse = sqrt(rmse / nreported)
    end if

    write(DEV_OUT,110)
    write(DEV_OUT,150) serr
    write(DEV_OUT,160) lerr
    write(DEV_OUT,170) aerr
    write(DEV_OUT,180) rmse

100 format('# Individual bonds')
110 format('# --------------------------- = ----------------------------- -------------------------------')
120 format('# Indx Name Type  RIdx  RName    Indx  Name Type  RIdx  RName   Hii(QM)   Hii(MM) Diff(MM-QM)')
130 format('# ---- ---- ---- ------ ----- = ------ ---- ---- ------ ----- --------- --------- -----------')
140 format(I6,1X,A4,1X,A4,1X,I6,1X,A5,3X,I6,1X,A4,1X,A4,1X,I6,1X,A5,1X,F9.4,1X,F9.2,1X,F11.2)
150 format('# Minimum unsigned difference (SUD)  = ',F9.4)
160 format('# Largest unsigned difference (MUD)  = ',F9.4)
170 format('# Average unsigned difference (AD)   = ',F9.4)
180 format('# Root mean square difference (RMSD) = ',F9.4)


end subroutine ffdev_hessian_print_trg_ihess_bonds

!===============================================================================
! subroutine:  ffdev_hessian_print_trg_ihess_angles
!===============================================================================

subroutine ffdev_hessian_print_trg_ihess_angles(top,geo,onlyffopt)

    use ffdev_topology
    use ffdev_geometry

    implicit none
    type(TOPOLOGY)  :: top
    type(GEOMETRY)  :: geo
    logical         :: onlyffopt
    ! --------------------------------------------
    integer         :: i,ai,aj,ak,at,nreported
    real(DEVDP)     :: target_k,model_k,diff
    real(DEVDP)     :: serr,lerr,aerr,rmse
    ! --------------------------------------------------------------------------

    if( top%nangles .le. 0 ) return ! no data - exit

    write(DEV_OUT,*)
    write(DEV_OUT,100)
    write(DEV_OUT,110)
    write(DEV_OUT,120)
    write(DEV_OUT,130)

    nreported = 0
    serr = 0.0d0
    lerr = 0.0d0
    aerr = 0.0d0
    rmse = 0.0d0

    do i=1,top%nangles
        ai = top%angles(i)%ai
        aj = top%angles(i)%aj
        ak = top%angles(i)%ak
        at = top%angles(i)%at

        if( onlyffopt ) then
            if( .not. top%angle_types(at)%ffoptactive ) cycle
        end if

        target_k = geo%trg_ihess_angles(i)
        model_k = geo%ihess_angles(i)
        diff = model_k - target_k
        nreported = nreported + 1
        write(DEV_OUT,140) ai, top%atoms(ai)%name, top%atom_types(top%atoms(ai)%typeid)%name, &
                            top%atoms(ai)%residx, top%atoms(ai)%resname, &
                            aj, top%atoms(aj)%name, top%atom_types(top%atoms(aj)%typeid)%name, &
                            top%atoms(aj)%residx, top%atoms(aj)%resname, &
                            ak, top%atoms(ak)%name, top%atom_types(top%atoms(ak)%typeid)%name, &
                            top%atoms(ak)%residx, top%atoms(ak)%resname, &
                            target_k,model_k,diff
        if( nreported == 1 ) serr = abs(diff)
        serr = min(serr,abs(diff))
        lerr = max(lerr,abs(diff))
        aerr = aerr + abs(diff)
        rmse = rmse + diff**2
    end do

    if( nreported > 0 ) then
        aerr = aerr / nreported
        rmse = sqrt(rmse / nreported)
    end if

    write(DEV_OUT,110)
    write(DEV_OUT,150) serr
    write(DEV_OUT,160) lerr
    write(DEV_OUT,170) aerr
    write(DEV_OUT,180) rmse

100 format('# Individual angles')
110 format('# --------------------------- = ----------------------------- =&
           & ----------------------------- --------------------------------')
120 format('# Indx Name Type  RIdx  RName    Indx  Name Type  RIdx  RName&
           &    Indx  Name Type  RIdx  RName   Hii(QM)   Hii(MM) Diff(MM-QM)')
130 format('# ---- ---- ---- ------ ----- = ------ ---- ---- ------ ----- =&
             & ------ ---- ---- ------ ----- --------- --------- -----------')
140 format(I6,1X,A4,1X,A4,1X,I6,1X,A5,3X,I6,1X,A4,1X,A4,1X,I6,1X,A5,3X,I6,1X,A4,1X,A4,1X,I6,1X,A5,1X,F9.2,1X,F9.2,1X,F11.2)
150 format('# Minimum unsigned difference (SUD)  = ',F9.2)
160 format('# Largest unsigned difference (MUD)  = ',F9.2)
170 format('# Average unsigned difference (AD)   = ',F9.2)
180 format('# Root mean square difference (RMSD) = ',F9.2)

end subroutine ffdev_hessian_print_trg_ihess_angles

! ==============================================================================
! subroutine ffdev_hessian_calc_trg_freqs
! ==============================================================================

subroutine ffdev_hessian_calc_trg_freqs(geo)

    use ffdev_topology
    use ffdev_geometry
    use smf_periodic_table_dat
    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer                 :: i,j,k,l,info,lwork,alloc_stat
    real(DEVDP)             :: m1,m2,tmp(1),v,s
    real(DEVDP),allocatable :: work(:)
    ! --------------------------------------------------------------------------

    ! allocate data

    if( geo%natoms .le. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Number of atoms has to be greater than zero for target frequencies!')
    end if

    allocate(geo%trg_freq(3*geo%natoms), geo%trg_nmodes(3,geo%natoms,3,geo%natoms), stat = alloc_stat)
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate arrays for target frequencies!')
    end if

    geo%trg_freq(:) = 0.0d0
    geo%trg_nmodes(:,:,:,:) = 0.0d0

    ! keep hessian as it is

    ! update hessian matrix by atom masses
    do i=1,geo%natoms
        m1 = sqrt(1.0d0 / pt_masses(geo%z(i)))
        do j=1,3
            do k=1,geo%natoms
                m2 = sqrt(1.0d0 / pt_masses(geo%z(k)))
                do l=1,3
                    geo%trg_nmodes(j,i,l,k) =  geo%trg_hess(j,i,l,k)*m1*m2
                end do
            end do
        end do
    end do

    ! get optimal work size
    lwork = -1
    call dsyev('V','L',geo%natoms*3, geo%trg_nmodes, geo%natoms*3, geo%trg_freq, tmp, lwork, info)
    lwork = INT(tmp(1))

    ! allocate data
    allocate(work(lwork), stat = alloc_stat)
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate array for force matrix diagonalization!')
    end if

    ! diagonalize matrix
    call dsyev('V','L',geo%natoms*3, geo%trg_nmodes, geo%natoms*3, geo%trg_freq, work, lwork, info)

    if( info .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Force matrix diagonalization failed for traget hesssian!')
    end if

    deallocate(work)

    ! convert to frequencies
    do i=1,3*geo%natoms
        v = geo%trg_freq(i)
        s = 1.0
        if( v .lt. 0.0 ) then
            s = -1.0
            v = abs(v)
        end if
        v = sqrt(v)*s
        geo%trg_freq(i) = v*108.596538771 ! TODO - better number
    end do

end subroutine ffdev_hessian_calc_trg_freqs

! ------------------------------------------------------------------------------

end module ffdev_hessian_utils
