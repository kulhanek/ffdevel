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

module ffdev_geometry

use ffdev_geometry_dat
use ffdev_constants
use ffdev_variables

contains

! ==============================================================================
! subroutine ffdev_geometry_init
! ==============================================================================

subroutine ffdev_geometry_init(geo)

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------------------------------------

    geo%id = 0
    geo%name = ''
    geo%title = ''
    geo%natoms = 0

    geo%bond_ene = 0
    geo%angle_ene = 0
    geo%dih_ene = 0
    geo%impropr_ene = 0

    geo%ele14_ene = 0
    geo%rep14_ene = 0
    geo%dis14_ene = 0

    geo%ele_ene = 0
    geo%rep_ene = 0
    geo%dis_ene = 0

    geo%solel_ene = 0
    geo%solnp_ene = 0

    geo%total_ene = 0

    geo%weight = 0
    geo%trg_energy = 0
    geo%weight = 1.0

    geo%trg_ene_loaded      = .false.
    geo%trg_crd_loaded      = .false.
    geo%trg_grd_loaded      = .false.
    geo%trg_hess_loaded     = .false.
    geo%trg_freq_loaded     = .false.
    geo%trg_ihess_loaded    = .false.
    geo%trg_esp_loaded      = .false.
    geo%trg_crd_optimized   = .false.
    geo%trg_crd_optfailed   = .false.
    geo%esp_npoints         = 0

    geo%sup_chrg_loaded  = .false.

    geo%nrst        = 0
    geo%rst_energy  = 0.0

    geo%z           => null()
    geo%crd         => null()

    geo%grd         => null()
    geo%hess        => null()
    geo%nmodes      => null()
    geo%freq        => null()

    geo%ihess_bonds     => null()
    geo%ihess_angles    => null()

    geo%trg_crd             => null()
    geo%trg_grd             => null()
    geo%trg_cv_ijac         => null()
    geo%trg_cv_grad         => null()
    geo%trg_hess            => null()
    geo%trg_ihess_bonds     => null()
    geo%trg_ihess_angles    => null()
    geo%trg_nmodes          => null()
    geo%trg_freq            => null()
    geo%trg_esp             => null()

    geo%sup_chrg        => null()

    geo%rst             => null()
    geo%rst_grd         => null()

end subroutine ffdev_geometry_init

! ==============================================================================
! subroutine ffdev_geometry_init
! ==============================================================================

subroutine ffdev_geometry_destroy(geo)

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: i
    ! --------------------------------------------------------------------------

    if( associated(geo%z) ) then
        deallocate(geo%z)
    end if
    if( associated(geo%crd) ) then
        deallocate(geo%crd)
    end if

    if( associated(geo%trg_cv_ijac) ) then
        deallocate(geo%trg_cv_ijac)
    end if
    if( associated(geo%trg_cv_grad) ) then
        deallocate(geo%trg_cv_grad)
    end if

    if( associated(geo%grd) ) then
        deallocate(geo%grd)
    end if
    if( associated(geo%rst_grd) )  then
        deallocate(geo%rst_grd)
    end if
    if( associated(geo%hess) ) then
        deallocate(geo%hess)
    end if
    if( associated(geo%freq) ) then
        deallocate(geo%freq)
    end if
    if( associated(geo%ihess_bonds) ) then
        deallocate(geo%ihess_bonds)
    end if
    if( associated(geo%ihess_angles) ) then
        deallocate(geo%ihess_angles)
    end if

    if( associated(geo%trg_crd) ) then
        deallocate(geo%trg_crd)
    end if
    if( associated(geo%trg_grd) ) then
        deallocate(geo%trg_grd)
    end if
    if( associated(geo%trg_hess) ) then
        deallocate(geo%trg_hess)
    end if
    if( associated(geo%trg_ihess_bonds) ) then
        deallocate(geo%trg_ihess_bonds)
    end if
    if( associated(geo%trg_ihess_angles) ) then
        deallocate(geo%trg_ihess_angles)
    end if
    if( associated(geo%trg_freq) ) then
        deallocate(geo%trg_freq)
    end if

    if( associated(geo%trg_esp) ) then
        deallocate(geo%trg_esp)
    end if

    if( associated(geo%sup_chrg) ) then
        deallocate(geo%sup_chrg)
    end if

    if( associated(geo%rst) ) then
        do i=1,geo%nrst
            deallocate(geo%rst(i)%ai)
        end do
        deallocate(geo%rst)
    end if

    call ffdev_geometry_init(geo)

end subroutine ffdev_geometry_destroy

! ==============================================================================
! subroutine ffdev_geometry_load_xyz
! ==============================================================================

subroutine ffdev_geometry_load_xyz(geo,name)

    use smf_xyzfile
    use smf_xyzfile_type
    use ffdev_utils
    use smf_periodic_table

    implicit none
    type(GEOMETRY)      :: geo
    character(*)        :: name
    ! --------------------------------------------
    type(XYZFILE_TYPE)  :: fin
    integer             :: alloc_stat, i
    ! --------------------------------------------------------------------------

    ! load xyz file
    call init_xyz(fin)
    call open_xyz(DEV_XYZ,name,fin,'OLD')
    call read_xyz(DEV_XYZ,fin)

    ! allocate data
    geo%natoms = fin%natoms
    geo%name   = name
    geo%title  = fin%comment

    allocate( geo%crd(3,geo%natoms), geo%z(geo%natoms), stat = alloc_stat )
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate arays for geometry!')
    end if

    geo%crd(:,:) = fin%cvs(:,:)
    do i=1,fin%natoms
        ! is symbol?
        geo%z(i) = SearchZBySymbol(fin%symbols(i))
        if( geo%z(i) .eq. 0 ) then
            read(fin%symbols(i),*) geo%z(i)
        end if
    end do

    call close_xyz(DEV_XYZ,fin)
    call free_xyz(fin)

end subroutine ffdev_geometry_load_xyz

! ==============================================================================
! subroutine ffdev_geometry_load_xyz_snapshot
! ==============================================================================

subroutine ffdev_geometry_load_xyz_snapshot(geo,fin)

    use smf_xyzfile
    use smf_xyzfile_type
    use ffdev_utils
    use smf_periodic_table

    implicit none
    type(GEOMETRY)      :: geo
    type(XYZFILE_TYPE)  :: fin
    ! --------------------------------------------
    integer             :: alloc_stat, i
    ! --------------------------------------------------------------------------

    ! allocate data
    geo%natoms = fin%natoms
    geo%name   = 'snapshot'
    geo%title  = fin%comment

    allocate( geo%crd(3,geo%natoms), geo%z(geo%natoms), stat = alloc_stat )
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate arays for geometry!')
    end if

    geo%crd(:,:) = fin%cvs(:,:)
    do i=1,fin%natoms
        ! is symbol?
        geo%z(i) = SearchZBySymbol(fin%symbols(i))
        if( geo%z(i) .eq. 0 ) then
            read(fin%symbols(i),*) geo%z(i)
        end if
    end do

end subroutine ffdev_geometry_load_xyz_snapshot

! ==============================================================================
! subroutine ffdev_geometry_save_xyz
! ==============================================================================

subroutine ffdev_geometry_save_xyz(geo,name)

    use smf_xyzfile
    use smf_xyzfile_type
    use ffdev_utils
    use ffdev_topology
    use smf_periodic_table_dat

    implicit none
    type(GEOMETRY)      :: geo
    character(*)        :: name
    ! --------------------------------------------
    type(XYZFILE_TYPE)  :: fout
    integer             :: i
    ! --------------------------------------------------------------------------

    ! load xyz file
    call init_xyz(fout)
    call allocate_xyz(fout,geo%natoms)

    ! copy data
    fout%cvs(:,:) = geo%crd(:,:)
    fout%comment  = 'ffdevel xyz file'

    do i=1,geo%natoms
        fout%symbols(i) = pt_symbols(geo%z(i))
    end do

    ! write data
    call open_xyz(DEV_XYZ,name,fout,'UNKNOWN')
    call write_xyz(DEV_XYZ,fout)
    call close_xyz(DEV_XYZ,fout)

    call free_xyz(fout)

end subroutine ffdev_geometry_save_xyz

! ==============================================================================
! subroutine ffdev_geometry_save_xyz_snapshot
! ==============================================================================

subroutine ffdev_geometry_save_xyz_snapshot(geo,fout)

    use smf_xyzfile
    use smf_xyzfile_type
    use ffdev_utils
    use ffdev_topology
    use smf_periodic_table_dat

    implicit none
    type(GEOMETRY)      :: geo
    type(XYZFILE_TYPE)  :: fout
    ! --------------------------------------------
    integer             :: i
    ! --------------------------------------------------------------------------

    ! copy data
    fout%cvs(:,:) = geo%crd(:,:)
    write(fout%comment,150) geo%total_ene

    do i=1,geo%natoms
        fout%symbols(i) = pt_symbols(geo%z(i))
    end do

150 format('E=',F20.10)

end subroutine ffdev_geometry_save_xyz_snapshot

! ==============================================================================
! subroutine ffdev_geometry_load_point
! ==============================================================================

subroutine ffdev_geometry_load_point(geo,name)

    use smf_xyzfile
    use smf_xyzfile_type
    use ffdev_utils
    use smf_periodic_table

    implicit none
    type(GEOMETRY)      :: geo
    character(*)        :: name
    ! --------------------------------------------------------------------------

    geo%name = name

    ! open file
    call ffdev_utils_open(DEV_GEO,name,'O')

    ! read 1 point
    call ffdev_geometry_load_1point(geo,.false.)

    ! close file
    close(DEV_GEO)

end subroutine ffdev_geometry_load_point

! ==============================================================================
! subroutine ffdev_geometry_num_of_points
! ==============================================================================

integer function ffdev_geometry_num_of_points(name)

    use smf_xyzfile
    use smf_xyzfile_type
    use ffdev_utils
    use smf_periodic_table

    implicit none
    character(*)        :: name
    ! --------------------------------------------
    type(GEOMETRY)      :: geo
    ! --------------------------------------------------------------------------

    ! open file
    call ffdev_utils_open(DEV_GEO,name,'O')

    ffdev_geometry_num_of_points = 0
    do while(.true.)
        ! init empty geo
        call ffdev_geometry_init(geo)
        ! read 1 point
        call ffdev_geometry_load_1point(geo,.true.)
        ! was it read?
        if( geo%natoms .eq. 0 ) then
            call ffdev_geometry_destroy(geo)
            exit   ! no -> exit
        end if
        ffdev_geometry_num_of_points = ffdev_geometry_num_of_points + 1
        ! release data
        call ffdev_geometry_destroy(geo)
    end do

    ! close file
    close(DEV_GEO)

end function ffdev_geometry_num_of_points

! ==============================================================================
! subroutine ffdev_geometry_load_1point
! ==============================================================================

subroutine ffdev_geometry_load_1point(geo,stream)

    use smf_xyzfile
    use smf_xyzfile_type
    use ffdev_utils
    use smf_periodic_table

    implicit none
    type(GEOMETRY)      :: geo
    logical             :: stream
    ! --------------------------------------------
    integer             :: i,j,k,l,alloc_stat,read_stat,ri
    character(len=255)  :: line,buffer
    character(len=80)   :: key,sym,subkey
    real(DEVDP)         :: rnum
    ! --------------------------------------------------------------------------

    ! load number of atoms - mandatory
    read(DEV_GEO,*,iostat = read_stat) geo%natoms
    if( read_stat .ne. 0 ) then
        if( stream ) then
            geo%natoms = 0
            return
        else
            call ffdev_utils_exit(DEV_ERR,1,'Unable to load number of atoms from geometry point!')
        end if
    end if

    ! load title - mandatory
    read(DEV_GEO,'(A80)',iostat = read_stat) geo%title
    if( read_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to load title from geometry point!')
    end if

    ! load geometry - mandatory
    allocate( geo%z(geo%natoms), geo%crd(3,geo%natoms), stat = alloc_stat )
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate arays for geometry!')
    end if
    do i=1,geo%natoms
        read(DEV_GEO,'(A255)',iostat = read_stat) line
        if( read_stat .ne. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to load line with coordinates!')
        end if
        read(line,*,iostat = read_stat) sym, geo%crd(1,i), geo%crd(2,i), geo%crd(3,i)
        if( read_stat .ne. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to load coordinates!')
        end if
        geo%z(i) = SearchZBySymbol(sym)
        if( geo%z(i) .eq. 0 ) then
            read(sym,*) geo%z(i)
        end if
    end do

    ! always load trg_geo
        allocate( geo%trg_crd(3,geo%natoms), stat = alloc_stat )
        if( alloc_stat .ne. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate arays for geometry!')
        end if
        geo%trg_crd = geo%crd
        geo%trg_crd_loaded = .true.

    ! extra data - optional
    do while( .true. )
        ! read key line
        read(DEV_GEO,'(A)',iostat = read_stat) line

        if( read_stat .lt. 0 ) exit ! end of file
        if( read_stat .gt. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to read data key token!')
        end if

        ! is it a number?
        read(line,*,iostat = read_stat) k
        if( read_stat .eq. 0 ) then
            ! backspace record and return
            backspace(DEV_GEO)
            exit
        end if

        ! get subkey - optional
        subkey = ''
        read(line,*,iostat = read_stat) key, subkey

        ! parse keys
        select case(trim(key))
            case('WEIGHT')
                read(DEV_GEO,*,iostat = read_stat) geo%weight
                if( read_stat .ne. 0 ) then
                    call ffdev_utils_exit(DEV_ERR,1,'Unable to read point weight!')
                end if
            case('ENERGY')
                read(DEV_GEO,*,iostat = read_stat) rnum
                if( read_stat .ne. 0 ) then
                    call ffdev_utils_exit(DEV_ERR,1,'Unable to read point energy!')
                end if
                if( (trim(subkey) .eq. '') .or. (trim(subkey) .eq. trim(LoadEnergy)) ) then
                    geo%trg_energy = rnum
                    geo%trg_ene_loaded = .true.
                end if
            case('GRADIENT')
                allocate( geo%trg_grd(3,geo%natoms), stat = alloc_stat )
                if( alloc_stat .ne. 0 ) then
                    call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate arays for trg_grd!')
                end if
                do i=1,geo%natoms
                    read(DEV_GEO,*,iostat = read_stat) geo%trg_grd(1,i), geo%trg_grd(2,i), geo%trg_grd(3,i)
                    if( read_stat .ne. 0 ) then
                        write(buffer,'(A,I3)') 'Unable to read GRADIENT entry! Gradient line = ',i
                        call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                    end if
                end do
                geo%trg_grd_loaded = .true.
            case('HESSIAN')
                allocate( geo%trg_hess(3,geo%natoms,3,geo%natoms), stat = alloc_stat )
                if( alloc_stat .ne. 0 ) then
                    call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate arays for trg_hess!')
                end if
                do i=1,geo%natoms
                    do j=1,3
                        read(DEV_GEO,*,iostat = read_stat) ((geo%trg_hess(j,i,k,l), k=1,3), l=1,geo%natoms)
                        if( read_stat .ne. 0 ) then
                            write(buffer,'(A,I3)') 'Unable to read HESSIAN entry! Hessian line = ',(i-1)*3 + j
                            call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                        end if
                    end do
                end do
                geo%trg_hess_loaded = .true.
            case('ESP')
                ! read number of ESP points
                read(DEV_GEO,*,iostat = read_stat) geo%esp_npoints
                if( read_stat .ne. 0 ) then
                    write(buffer,'(A)') 'Unable to read ESP entry - number of ESP points!'
                    call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                end if
                if( geo%esp_npoints .le. 0 ) then
                    write(buffer,'(A)') 'Nunber of ESP points must be larger than zero!'
                    call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                end if
                allocate( geo%trg_esp(4,geo%esp_npoints), stat = alloc_stat )
                if( alloc_stat .ne. 0 ) then
                    call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate arays for ESP!')
                end if
                do i=1,geo%esp_npoints
                    read(DEV_GEO,*,iostat = read_stat) geo%trg_esp(1,i), geo%trg_esp(2,i), &
                                                       geo%trg_esp(3,i), geo%trg_esp(4,i)
                    if( read_stat .ne. 0 ) then
                        write(buffer,'(A,I3)') 'Unable to read ESP entry! ESP line = ',i
                        call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                    end if
                end do
                geo%trg_esp_loaded = .true.
          case('CHARGES')
                if( (trim(subkey) .eq. '') .or. (trim(subkey) .eq. trim(LoadCharges)) ) then
                    allocate( geo%sup_chrg(geo%natoms), stat = alloc_stat )
                    if( alloc_stat .ne. 0 ) then
                        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate arays for CHARGES!')
                    end if
                    geo%sup_chrg(:) = 0.0d0
                    do i=1,geo%natoms
                        read(DEV_GEO,*,iostat = read_stat) ri, geo%sup_chrg(i)
                        if( read_stat .ne. 0 ) then
                            write(buffer,'(A,I3)') 'Unable to read CHARGES entry! CHARGES line = ',i
                            call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                        end if
                        if( ri .ne. i ) then
                            write(buffer,'(A,I3)') 'Miss-aligned CHARGES entry! CHARGES line = ',i
                            call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                        end if
                    end do
                    geo%sup_chrg_loaded = .true.
                else
                    ! skip this block
                    do i=1,geo%natoms
                        read(DEV_GEO,*,iostat = read_stat) buffer
                        if( read_stat .ne. 0 ) then
                            write(buffer,'(A,I3)') 'Unable to read CHARGES entry! CHARGES line = ',i
                            call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                        end if
                    end do
                end if
            case('RST')
                read(DEV_GEO,*,iostat = read_stat) geo%nrst
                if( read_stat .ne. 0 ) then
                    call ffdev_utils_exit(DEV_ERR,1,'Unable to read nrst entry!')
                end if
                if( geo%nrst .gt. 0 ) then
                    allocate( geo%rst(geo%nrst), stat = alloc_stat )
                    if( alloc_stat .ne. 0 ) then
                        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate aray for rst!')
                    end if
                    do i=1,geo%nrst
                        read(DEV_GEO,'(A255)',iostat = read_stat) line
                        if( read_stat .ne. 0 ) then
                            write(buffer,'(A,I3)') 'Unable to read RST entry! RST line = ',i
                            call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                        end if
                        geo%rst(i)%cvtype = ''
                        j = 0
                        read(line,*,iostat = read_stat) j,geo%rst(i)%cvtype
                        if( i .ne. j ) then
                            write(buffer,'(A,I3)') 'Unable to read RST entry - order mismatch! RST line = ',i
                            call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                        end if
                        select case(trim(geo%rst(i)%cvtype))
                            case('B')
                                allocate( geo%rst(i)%ai(2), stat = alloc_stat )
                                if( alloc_stat .ne. 0 ) then
                                    write(buffer,'(A,I3)') 'Unable to allocate ai for RST entry B! RST line = ',i
                                    call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                                end if
                                read(line,*,iostat = read_stat) j,geo%rst(i)%cvtype,geo%rst(i)%trg_value, geo%rst(i)%ai(1), &
                                                                   geo%rst(i)%ai(2)
                                if( read_stat .ne. 0 ) then
                                    write(buffer,'(A,I3)') 'Unable to read RST entry B! RST line = ',i
                                    call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                                end if
                            case('A')
                                allocate( geo%rst(i)%ai(3), stat = alloc_stat )
                                if( alloc_stat .ne. 0 ) then
                                    write(buffer,'(A,I3)') 'Unable to allocate ai for RST entry A! RST line = ',i
                                    call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                                end if
                                read(line,*,iostat = read_stat) j,geo%rst(i)%cvtype,geo%rst(i)%trg_value,geo%rst(i)%ai(1), &
                                                                   geo%rst(i)%ai(2),geo%rst(i)%ai(3)
                                if( read_stat .ne. 0 ) then
                                    write(buffer,'(A,I3)') 'Unable to read RST entry A! RST line = ',i
                                    call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                                end if
                                ! convert to rad
                                geo%rst(i)%trg_value = geo%rst(i)%trg_value * DEV_D2R
                            case('D')
                                allocate( geo%rst(i)%ai(4), stat = alloc_stat )
                                if( alloc_stat .ne. 0 ) then
                                    write(buffer,'(A,I3)') 'Unable to allocate ai for RST entry D! RST line = ',i
                                    call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                                end if
                                read(line,*,iostat = read_stat) j,geo%rst(i)%cvtype,geo%rst(i)%trg_value,geo%rst(i)%ai(1), &
                                                                   geo%rst(i)%ai(2),geo%rst(i)%ai(3),geo%rst(i)%ai(4)
                                if( read_stat .ne. 0 ) then
                                    write(buffer,'(A,I3)') 'Unable to read RST entry D! RST line = ',i
                                    call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                                end if
                                ! convert to rad
                                geo%rst(i)%trg_value = geo%rst(i)%trg_value * DEV_D2R
                            case default
                                write(buffer,'(A,A,A,I3)') 'Unsupported RST type ',trim(geo%rst(i)%cvtype),'! RST line = ',i
                                call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
                        end select
                    end do
                end if
            case default
                call ffdev_utils_exit(DEV_ERR,1,'Unrecognized data point key ''' // trim(key) // '''!')
        end select
    end do

end subroutine ffdev_geometry_load_1point

! ==============================================================================
! subroutine ffdev_geometry_save_point
! ==============================================================================

subroutine ffdev_geometry_save_point(geo,name,trg)

    use ffdev_utils
    use smf_periodic_table_dat

    implicit none
    type(GEOMETRY)      :: geo
    character(*)        :: name
    logical             :: trg
    ! --------------------------------------------
    integer             :: i,j,k,l,write_stat
    ! --------------------------------------------------------------------------

    geo%name = name

    ! open file
    call ffdev_utils_open(DEV_GEO,name,'U')

    ! number of atoms
    write(DEV_GEO,'(I8)',iostat = write_stat) geo%natoms
    if( write_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to save number of atoms!')
    end if

    ! title
    write(DEV_GEO,'(A80)',iostat = write_stat) geo%title
    if( write_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to save title!')
    end if

    if( trg ) then
        ! save geometry - mandatory - target coordinates
        do i=1,geo%natoms
            write(DEV_GEO,'(A2,1X,F12.6,1X,F12.6,1X,F12.6)',iostat = write_stat) &
                           pt_symbols(geo%z(i)), geo%trg_crd(1,i), geo%trg_crd(2,i), geo%trg_crd(3,i)
            if( write_stat .ne. 0 ) then
                call ffdev_utils_exit(DEV_ERR,1,'Unable to save line with coordinates!')
            end if
        end do

        ! close file
        close(DEV_GEO)

        ! exit
        return
    end if

    ! save geometry - mandatory
    do i=1,geo%natoms
        write(DEV_GEO,'(A2,1X,F12.6,1X,F12.6,1X,F12.6)',iostat = write_stat) &
                       pt_symbols(geo%z(i)), geo%crd(1,i), geo%crd(2,i), geo%crd(3,i)
        if( write_stat .ne. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to save line with coordinates!')
        end if
    end do

    ! extra data - optional
    write(DEV_GEO,'(A)',iostat = write_stat) 'WEIGHT'
    write(DEV_GEO,'(F12.6)',iostat = write_stat) geo%weight
    if( write_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to save line with weight!')
    end if

    write(DEV_GEO,'(A)',iostat = write_stat) 'ENERGY'
    write(DEV_GEO,'(F20.6)',iostat = write_stat) geo%total_ene
    if( write_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to save line with energy!')
    end if

    if( associated(geo%grd) ) then
        write(DEV_GEO,'(A)',iostat = write_stat) 'GRADIENT'
        do i=1,geo%natoms
            write(DEV_GEO,'(F12.6,1X,F12.6,1X,F12.6)',iostat = write_stat) &
                           geo%grd(1,i), geo%grd(2,i), geo%grd(3,i)
            if( write_stat .ne. 0 ) then
                call ffdev_utils_exit(DEV_ERR,1,'Unable to save line with gradient!')
            end if
        end do
    end if

    if( associated(geo%hess) ) then
        write(DEV_GEO,'(A)',iostat = write_stat) 'HESSIAN'
        do i=1,geo%natoms
            do j=1,3
                do k=1,geo%natoms
                    do l=1,3
                        write(DEV_GEO,'(F12.6,1X)',iostat = write_stat,advance='NO') geo%hess(j,i,l,k)
                        if( write_stat .ne. 0 ) then
                            call ffdev_utils_exit(DEV_ERR,1,'Unable to save line with hessian!')
                        end if
                    end do
                end do
                write(DEV_GEO,*)
            end do
        end do
    end if

    ! close file
    close(DEV_GEO)

end subroutine ffdev_geometry_save_point

! ==============================================================================
! subroutine ffdev_geometry_save_optpts
! ==============================================================================

subroutine ffdev_geometry_save_optpts(geo,name)

    use ffdev_utils

    implicit none
    type(GEOMETRY)      :: geo
    character(*)        :: name
    ! --------------------------------------------------------------------------

    geo%name = name
    call ffdev_utils_open(DEV_GEO,name,'U')
    call ffdev_geometry_write_optpts(geo,DEV_GEO)
    close(DEV_GEO)

end subroutine ffdev_geometry_save_optpts

! ==============================================================================

subroutine ffdev_geometry_write_optpts(geo,fout)

    use ffdev_utils
    use smf_periodic_table_dat

    implicit none
    type(GEOMETRY), intent(in) :: geo
    integer, intent(in) :: fout
    integer             :: i,write_stat
    character(len=255)  :: buffer
    ! --------------------------------------------------------------------------

    ! number of atoms
    write(fout,'(I8)',iostat = write_stat) geo%natoms
    if( write_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to save number of atoms!')
    end if

    ! title
    write(fout,'(A80)',iostat = write_stat) geo%title
    if( write_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to save title!')
    end if

    ! save geometry - mandatory
    do i=1,geo%natoms
        write(fout,'(A2,1X,F12.6,1X,F12.6,1X,F12.6)',iostat = write_stat) &
                       pt_symbols(geo%z(i)), geo%crd(1,i), geo%crd(2,i), geo%crd(3,i)
        if( write_stat .ne. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to save line with coordinates!')
        end if
    end do

    ! energy
    write(fout,'(A)',iostat = write_stat) 'ENERGY'
    ! geo%total_ene - this is a potential energy, energy of restraints is not included
    write(fout,'(F20.6)',iostat = write_stat) geo%total_ene
    if( write_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to save line with energy!')
    end if

    ! CVs
    if( geo%nrst .gt. 0 ) then
        write(fout,'(A)',iostat = write_stat) 'RST'
        write(fout,'(I5)',iostat = write_stat) geo%nrst
        if( write_stat .ne. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to save line with RST!')
        end if
        do i=1,geo%nrst
            ! here - we use intentionally the current CV values
            select case(trim(geo%rst(i)%cvtype))
                case('B')
                    write(fout,10,iostat = write_stat) i, geo%rst(i)%value, &
                            geo%rst(i)%ai(1), geo%rst(i)%ai(2)
                case('A')
                    write(fout,20,iostat = write_stat) i, geo%rst(i)%value * DEV_R2D, &
                            geo%rst(i)%ai(1), geo%rst(i)%ai(2), geo%rst(i)%ai(3)
                case('D')
                    write(fout,30,iostat = write_stat) i, geo%rst(i)%value * DEV_R2D, &
                            geo%rst(i)%ai(1), geo%rst(i)%ai(2), geo%rst(i)%ai(3), geo%rst(i)%ai(4)
                case default
                    write(buffer,'(A,A,A,I3)') 'Unsupported RST type ',trim(geo%rst(i)%cvtype),'! RST CV = ',i
                    call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
            end select
            if( write_stat .ne. 0 ) then
                write(buffer,'(A,I3)') 'Unable to save line with CV = ',i
                call ffdev_utils_exit(DEV_ERR,1,trim(buffer))
            end if
        end do
    end if

10 format(I3,1X,'B',1X,F20.6,1X,I6,1X,I6)
20 format(I3,1X,'A',1X,F20.6,1X,I6,1X,I6,1X,I6)
30 format(I3,1X,'D',1X,F20.6,1X,I6,1X,I6,1X,I6,1X,I6)

end subroutine ffdev_geometry_write_optpts

! ==============================================================================
! subroutine ffdev_geometry_save_xyzr
! ==============================================================================

subroutine ffdev_geometry_save_xyzr(top,geo,name,trg)

    use ffdev_utils
    use smf_periodic_table_dat
    use ffdev_topology_dat

    implicit none
    type(TOPOLOGY)      :: top
    type(GEOMETRY)      :: geo
    character(*)        :: name
    logical             :: trg
    ! --------------------------------------------
    integer             :: i,j,ti,write_stat
    real(DEVDP)         :: rvdw
    ! --------------------------------------------------------------------------

    ! open file
    call ffdev_utils_open(DEV_GEO,name,'U')

    do i=1,geo%natoms
        ! get Rvdw
        rvdw = 0.0d0
        ti = top%atoms(i)%typeid
        do j=1,top%nnb_types
            if( (top%nb_types(j)%ti .eq. ti) .and. (top%nb_types(j)%tj .eq. ti) ) then
                rvdw = 0.5d0 * top%nb_types(j)%r0
                exit
            end if
        end do

        if( trg ) then
            ! target coordinates
            write(DEV_GEO,'(F12.6,1X,F12.6,1X,F12.6,1X,F12.6)',iostat = write_stat) &
                           geo%trg_crd(1,i), geo%trg_crd(2,i), geo%trg_crd(3,i), rvdw
        else
            ! opt coordinates
            write(DEV_GEO,'(F12.6,1X,F12.6,1X,F12.6,1X,F12.6)',iostat = write_stat) &
                           geo%crd(1,i), geo%crd(2,i), geo%crd(3,i), rvdw
        end if

        if( write_stat .ne. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to save line with coordinates!')
        end if
    end do

    ! close file
    close(DEV_GEO)

end subroutine ffdev_geometry_save_xyzr

! ==============================================================================
! subroutine ffdev_geometry_load_ginp
! ==============================================================================

subroutine ffdev_geometry_load_ginp(geo,name,mode)

    use smf_xyzfile
    use smf_xyzfile_type
    use ffdev_utils
    use smf_periodic_table

    implicit none
    type(GEOMETRY)      :: geo
    character(*)        :: name
    integer             :: mode
    ! --------------------------------------------
    integer             :: alloc_stat, i, read_stat
    ! --------------------------------------------------------------------------

    mode = 0

    ! open file
    call ffdev_utils_open(DEV_GEO,name,'O')

    ! load number of atoms - mandatory
    read(DEV_GEO,*,iostat = read_stat) geo%natoms, mode
    if( read_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to load number of atoms from input file!')
    end if

    geo%name   = name
    geo%title  = 'gaussian input file'

    allocate( geo%crd(3,geo%natoms), geo%z(geo%natoms), stat = alloc_stat )
    if( alloc_stat .ne. 0 ) then
        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate arays for geometry!')
    end if

    ! read atoms
    do i=1,geo%natoms
        read(DEV_GEO,*,iostat = read_stat) geo%z(i), geo%crd(1,i), geo%crd(2,i), geo%crd(3,i)
        if( read_stat .ne. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to load atom coordinates!')
        end if
        ! convert from au to A
        geo%crd(:,i) = geo%crd(:,i)*DEV_AU2A
    end do

    close(DEV_GEO)


end subroutine ffdev_geometry_load_ginp

! ==============================================================================
! subroutine ffdev_geometry_save_gout
! ==============================================================================

subroutine ffdev_geometry_save_gout(geo,name,mode)

    use smf_xyzfile
    use smf_xyzfile_type
    use ffdev_utils
    use smf_periodic_table

    implicit none
    type(GEOMETRY)      :: geo
    character(*)        :: name
    integer             :: mode
    ! --------------------------------------------
    integer             :: i,j,k,l,count,ni,nk
    double precision    :: fac
    ! --------------------------------------------------------------------------

    ! open file
    call ffdev_utils_open(DEV_GEO,name,'U')

    ! energy, dipole-moment (xyz)	    	E, Dip(I), I=1,3
    fac = DEV_KCL2HARTREE
    write(DEV_GEO,'(4D20.12)') geo%total_ene*fac, 0.0, 0.0, 0.0

    if( (mode .eq. 1) .or. (mode .eq. 2) ) then
    ! gradient on atom (xyz)	    	FX(J,I), J=1,3; I=1,NAtoms
        fac = DEV_KCL2HARTREE / DEV_A2AU
        do i = 1, geo%natoms
            write(DEV_GEO,'(3D20.12)') geo%grd(1,i)*fac, geo%grd(2,i)*fac,geo%grd(3,i)*fac
        end do
    end if

    ! polarizability	    	Polar(I), I=1,6	    	3D20.12
    write(DEV_GEO,'(3D20.12)') 0.0, 0.0, 0.0
    write(DEV_GEO,'(3D20.12)') 0.0, 0.0, 0.0

    ! dipole derivatives	    	DDip(I), I=1,9*NAtoms	    	3D20.12
    do i = 1, 3*geo%natoms
        write(DEV_GEO,'(3D20.12)') 0.0, 0.0, 0.0
    end do

    if( mode .eq. 2 ) then
        ! force constants	    	FFX(I), I=1,(3*NAtoms*(3*NAtoms+1))/2	    	3D20.12
        fac = DEV_KCL2HARTREE / DEV_A2AU**2
        count = 0
        do ni=1,3*geo%natoms
            do nk=1,ni
                i = (ni-1) / 3 + 1
                j = mod(ni-1,3) + 1
                k = (nk-1) / 3 + 1
                l = mod(nk-1,3) + 1
                write(DEV_GEO,'(D20.12)',ADVANCE='NO') geo%hess(j,i,l,k)*fac
                count = count + 1
                if( mod(count,3) .eq. 0 ) write(DEV_GEO,*)
            end do
        end do
        write(DEV_GEO,*)
    end if

    close(DEV_GEO)


end subroutine ffdev_geometry_save_gout

! ==============================================================================
! subroutine ffdev_geometry_info_input
! ==============================================================================

subroutine ffdev_geometry_info_input(geo)

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------------------------------------

    write(DEV_OUT,90)  trim(geo%name)
    write(DEV_OUT,95)  trim(geo%title)
    write(DEV_OUT,100) geo%natoms
    write(DEV_OUT,110) geo%nrst

 90 format('Geometry name          = ',A)
 95 format('Geometry comment       = ',A)
100 format('Number of atoms        = ',I6)
110 format('Number of CVs          = ',I6)

end subroutine ffdev_geometry_info_input

! ==============================================================================
! subroutine ffdev_geometry_info_point_header
! ==============================================================================

subroutine ffdev_geometry_info_point_header(mode)

    implicit none
    integer :: mode
    ! --------------------------------------------------------------------------

    select case(mode)
        case(GEO_INFO_ABSENERGY)
            write(DEV_OUT,10)
            write(DEV_OUT,90)
        case(GEO_INFO_RELENERGY)
            write(DEV_OUT,20)
            write(DEV_OUT,90)
       case default
            write(DEV_OUT,110)
            write(DEV_OUT,190)
    end select

 10 format('# ID   File                                     Weight     Abs Energy E G H X C')
 20 format('# ID   File                                     Weight     Rel Energy E G H X C')
 90 format('# ---- ---------------------------------------- ------ -------------- - - - - -')

110 format('# ID   File                                     Weight                E G H X C')
190 format('# ---- ---------------------------------------- ------ -------------- - - - - -')

end subroutine ffdev_geometry_info_point_header

! ==============================================================================
! subroutine ffdev_geometry_info_point
! ==============================================================================

subroutine ffdev_geometry_info_point(geo,mode)

    implicit none
    type(GEOMETRY)      :: geo
    integer             :: mode
    ! --------------------------------------------
    character(len=40)   :: lname
    integer             :: n
    ! --------------------------------------------------------------------------

    ! get 40 rightmost characters ....
    n = len_trim(geo%name)
    if( n .gt. 40 ) then
        lname = geo%name(n-39:n)
    else
        lname = geo%name(1:n)
    endif

    select case(mode)
        case(GEO_INFO_ABSENERGY)
            write(DEV_OUT,10) geo%id,adjustl(lname), geo%weight, geo%trg_energy, &
                              geo%trg_ene_loaded, geo%trg_grd_loaded, geo%trg_hess_loaded, &
                              geo%trg_esp_loaded, geo%sup_chrg_loaded
        case(GEO_INFO_RELENERGY)
            write(DEV_OUT,20) geo%id,adjustl(lname), geo%weight, geo%trg_energy, &
                              geo%trg_ene_loaded, geo%trg_grd_loaded, geo%trg_hess_loaded, &
                              geo%trg_esp_loaded, geo%sup_chrg_loaded
        case default
            write(DEV_OUT,30) geo%id,adjustl(lname), geo%weight, &
                              geo%trg_ene_loaded, geo%trg_grd_loaded, geo%trg_hess_loaded, &
                              geo%trg_esp_loaded, geo%sup_chrg_loaded
    end select

! '# ---- -------------------- ------ - - - -'

  10 format(I6,1X,A40,1X,F6.3,1X,E14.6,1X,A1,1X,A1,1X,A1,1X,L1,1X,L1,1X,L1,1X,L1,1X,L1,1X,A1,1X,L1)
  20 format(I6,1X,A40,1X,F6.3,1X,F14.4,1X,A1,1X,A1,1X,A1,1X,L1,1X,L1,1X,L1,1X,L1,1X,L1,1X,A1,1X,L1)
  30 format(I6,1X,A40,1X,F6.3,1X,14X,  1X,A1,1X,A1,1X,A1,1X,L1,1X,L1,1X,L1,1X,L1,1X,L1,1X,A1,1X,L1)

end subroutine ffdev_geometry_info_point

! ==============================================================================
! subroutine ffdev_geometry_info_ene
! ==============================================================================

subroutine ffdev_geometry_info_ene(geo)

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------------------------------------

    write(DEV_OUT,100) geo%bond_ene
    write(DEV_OUT,110) geo%angle_ene
    write(DEV_OUT,120) geo%dih_ene
    write(DEV_OUT,130) geo%impropr_ene
    write(DEV_OUT,131) geo%dih_ene + geo%impropr_ene
    write(DEV_OUT,10)
    write(DEV_OUT,210) geo%ele_ene
    write(DEV_OUT,230) geo%rep_ene
    write(DEV_OUT,240) geo%dis_ene

    write(DEV_OUT,310) geo%ele14_ene
    write(DEV_OUT,330) geo%rep14_ene
    write(DEV_OUT,340) geo%dis14_ene
    write(DEV_OUT,10)
    write(DEV_OUT,172) geo%ele_ene + geo%ele14_ene
    write(DEV_OUT,174) geo%rep_ene + geo%rep14_ene
    write(DEV_OUT,176) geo%dis_ene + geo%dis14_ene
    write(DEV_OUT,10)
    write(DEV_OUT,177) geo%bond_ene + geo%angle_ene + geo%dih_ene + geo%impropr_ene
    write(DEV_OUT,178) geo%ele_ene + geo%ele14_ene + &
                       geo%rep_ene + geo%rep14_ene + geo%dis_ene + geo%dis14_ene
    write(DEV_OUT,10)
    write(DEV_OUT,410) geo%solel_ene
    write(DEV_OUT,420) geo%solnp_ene
    write(DEV_OUT,20)
    write(DEV_OUT,180) geo%total_ene

100 format('Ebonds     = ',F20.7)
110 format('Eangles    = ',F20.7)
120 format('Edihedrals = ',F20.7)
130 format('Eimpropers = ',F20.7)
131 format('Etot-dih   = ',F20.7)
 10 format('---------------------------------')
 20 format('=================================')
210 format('Eele       = ',F20.7)
230 format('Erep       = ',F20.7)
240 format('Edis       = ',F20.7)

310 format('Eele14     = ',F20.7)
330 format('Erep14     = ',F20.7)
340 format('Edis14     = ',F20.7)

172 format('Etot-ele   = ',F20.7)
174 format('Etot-rep   = ',F20.7)
176 format('Etot-dis   = ',F20.7)

177 format('Etot-bn    = ',F20.7)
178 format('Etot-nb    = ',F20.7)
180 format('Etotal     = ',F20.7)

410 format('Esol-el    = ',F20.7)
420 format('Esol-np    = ',F20.7)

end subroutine ffdev_geometry_info_ene

! ==============================================================================
! subroutine ffdev_geometry_info_ene_amber
! ==============================================================================

subroutine ffdev_geometry_info_ene_amber(geo,top)

    use ffdev_topology_dat, only: TOPOLOGY
    use smf_periodic_table_dat, only: pt_symbols

    implicit none
    type(GEOMETRY), intent(in)           :: geo
    type(TOPOLOGY), intent(in), optional :: top
    real(DEVDP)                         :: rms, gmax
    integer                             :: location(2), atom_index, z
    character(4)                        :: atom_name
    ! --------------------------------------------------------------------------

    rms = 0.0d0
    gmax = 0.0d0
    atom_index = 0
    atom_name = '0'
    if( associated(geo%grd) .and. geo%natoms > 0 ) then
        rms = sqrt(sum(geo%grd**2)/real(size(geo%grd),DEVDP))
        ! Sander identifies the largest absolute Cartesian component.
        location = maxloc(abs(geo%grd))
        atom_index = location(2)
        gmax = abs(geo%grd(location(1),atom_index))
        if( present(top) ) then
            atom_name = adjustl(top%atoms(atom_index)%name)
        else if( associated(geo%z) ) then
            z = geo%z(atom_index)
            if( z >= lbound(pt_symbols,1) .and. z <= ubound(pt_symbols,1) ) atom_name = pt_symbols(z)
        end if
    end if

    ! Use the sander GB minimization layout for the single-point result.
    write(DEV_OUT,10)
    write(DEV_OUT,20) 0, geo%total_ene + geo%rst_energy, rms, gmax, atom_name, atom_index
    write(DEV_OUT,30) 'BOND   ', geo%bond_ene, 'ANGLE  ', geo%angle_ene, 'DIHED     ', geo%dih_ene + geo%impropr_ene
    write(DEV_OUT,30) 'VDWAALS', geo%rep_ene + geo%dis_ene, 'EEL    ', geo%ele_ene, 'EGB       ', geo%solel_ene
    write(DEV_OUT,30) '1-4 VDW', geo%rep14_ene + geo%dis14_ene, '1-4 EEL', geo%ele14_ene, 'RESTRAINT ', geo%rst_energy
    write(DEV_OUT,40) geo%solnp_ene

10 format(/,'       NSTEP       ENERGY          RMS            GMAX         NAME    NUMBER')
20 format(5X,I5,6X,ES11.4,2(4X,ES11.4),5X,A4,I9,/)
30 format(5X,2(A7,' = ',F13.4,2X),A10,' = ',F13.4)
40 format(5X,'ESURF   = ',F13.4)

end subroutine ffdev_geometry_info_ene_amber

! ==============================================================================
! subroutine ffdev_geometry_info_point_header
! ==============================================================================

subroutine ffdev_geometry_print_xyz(geo)

    use smf_periodic_table_dat

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: i
    ! --------------------------------------------------------------------------

    write(DEV_OUT,5) geo%natoms
    write(DEV_OUT,10)
    write(DEV_OUT,20)

    do i=1,geo%natoms
        write(DEV_OUT,30) i,geo%z(i),pt_symbols(geo%z(i)), &
                          geo%crd(1,i), geo%crd(2,i), geo%crd(3,i)
    end do

 5 format('# FFDEVEL XYZ ',I8)
10 format('# ID    Z Sym         X                Y               Z        ')
20 format('# ---- -- --- ---------------- ---------------- ----------------')
30 format(I6,1X,I2,1X,A3,1X,F16.8,1X,F16.8,1X,F16.8)

end subroutine ffdev_geometry_print_xyz

! ==============================================================================
! subroutine ffdev_geometry_copy
! geo1 <- geo2
! ==============================================================================

subroutine ffdev_geometry_copy(geo1,geo2)

    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo1
    type(GEOMETRY)  :: geo2
    ! --------------------------------------------
    integer         :: alloc_stat, i
    ! --------------------------------------------------------------------------

    geo1%natoms = geo2%natoms
    geo1%name = geo2%name
    geo1%title = geo2%title

    if( geo1%natoms .gt. 0 ) then
        allocate(geo1%crd(3,geo1%natoms), stat = alloc_stat)
        if( alloc_stat .ne. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate crd array for geometry!')
        end if
        geo1%crd(:,:) = geo2%crd(:,:)
    end if

    geo1%nrst = geo2%nrst
    if( geo1%natoms .gt. 0 ) then
        allocate(geo1%rst(geo1%nrst), stat = alloc_stat)
        if( alloc_stat .ne. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate rst array for geometry!')
        end if
        do i=1,geo1%nrst
            geo1%rst(i)%trg_value = geo2%rst(i)%trg_value
            geo1%rst(i)%cvtype = geo2%rst(i)%cvtype
            select case(trim(geo1%rst(i)%cvtype))
                case('B')
                    allocate(geo1%rst(i)%ai(2), stat = alloc_stat)
                    if( alloc_stat .ne. 0 ) then
                        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate ai array for geometry!')
                    end if
                case('A')
                    allocate(geo1%rst(i)%ai(3), stat = alloc_stat)
                    if( alloc_stat .ne. 0 ) then
                        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate ai array for geometry!')
                    end if
                case('D')
                    allocate(geo1%rst(i)%ai(4), stat = alloc_stat)
                    if( alloc_stat .ne. 0 ) then
                        call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate ai array for geometry!')
                    end if
                case default
                    call ffdev_utils_exit(DEV_ERR,1,'Unsupported CV in ffdev_geometry_copy!')
            end select
            geo1%rst(i)%ai(:) = geo2%rst(i)%ai(:)
        end do
    end if

end subroutine ffdev_geometry_copy

! ==============================================================================
! subroutine ffdev_geometry_allocate
! ==============================================================================

subroutine ffdev_geometry_allocate(geo,natoms)

    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    integer         :: natoms
    ! --------------------------------------------
    integer         :: alloc_stat
    ! --------------------------------------------------------------------------

    call ffdev_geometry_init(geo)

    geo%natoms = natoms
    geo%name = ''
    geo%title = ''

    if( geo%natoms .gt. 0 ) then
        allocate(geo%crd(3,geo%natoms), stat = alloc_stat)
        if( alloc_stat .ne. 0 ) then
            call ffdev_utils_exit(DEV_ERR,1,'Unable to allocate crd array for geometry!')
        end if
    end if

end subroutine ffdev_geometry_allocate

! ==============================================================================
! subroutine ffdev_geometry_check_z
! ==============================================================================

subroutine ffdev_geometry_check_z(top,geo)

    use ffdev_utils
    use ffdev_topology

    implicit none
    type(TOPOLOGY)  :: top
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer             :: i
    character(len=128)  :: msg
    ! --------------------------------------------------------------------------

    if( top%natoms .ne. geo%natoms ) then
        call ffdev_utils_exit(DEV_ERR,1,'Topology and geometry does not have the same number of atoms!')
    end if

    do i=1,top%natoms
        if( top%atom_types(top%atoms(i)%typeid)%z .ne. geo%z(i) ) then
            write(msg,'(A,I3,A,I2,A,I2)') 'Inconsistency at position: ',i,'! Topology atom Z: ', &
                             top%atom_types(top%atoms(i)%typeid)%z,' Geometry atom Z: ',geo%z(i)
            call ffdev_utils_exit(DEV_ERR,1,trim(msg))
        end if
    end do

end subroutine ffdev_geometry_check_z

! ==============================================================================
! subroutine ffdev_geometry_get_length
! ==============================================================================

real(DEVDP) function ffdev_geometry_get_length(crd,ai,aj)

    use ffdev_utils
    use ffdev_topology

    implicit none
    real(DEVDP)     :: crd(:,:)
    integer         :: ai
    integer         :: aj
    ! --------------------------------------------
    real(DEVDP)     :: v
    ! --------------------------------------------------------------------------

    v = 0.0
    v = v + (crd(1,ai) - crd(1,aj))**2
    v = v + (crd(2,ai) - crd(2,aj))**2
    v = v + (crd(3,ai) - crd(3,aj))**2
    ffdev_geometry_get_length = sqrt(v)

end function ffdev_geometry_get_length

! ==============================================================================
! subroutine ffdev_geometry_get_angle
! ==============================================================================

real(DEVDP) function ffdev_geometry_get_angle(crd,ai,aj,ak)

    use ffdev_utils
    use ffdev_topology

    implicit none
    real(DEVDP)     :: crd(:,:)
    integer         :: ai
    integer         :: aj
    integer         :: ak
    ! --------------------------------------------
    real(DEVDP)     :: bjiinv, bjkinv, bji2inv, bjk2inv
    real(DEVDP)     :: scp,angv
    real(DEVDP)     :: rji(3),rjk(3)
    ! --------------------------------------------------------------------------

    ! calculate rji and rjk
    rji(:) = crd(:,ai) - crd(:,aj)
    rjk(:) = crd(:,ak) - crd(:,aj)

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
    ffdev_geometry_get_angle = angv

end function ffdev_geometry_get_angle

! ==============================================================================
! subroutine ffdev_geometry_get_dihedral
! ==============================================================================

real(DEVDP) function ffdev_geometry_get_dihedral(crd,ai,aj,ak,al)

    use ffdev_utils
    use ffdev_topology

    implicit none
    real(DEVDP)     :: crd(:,:)
    integer         :: ai
    integer         :: aj
    integer         :: ak
    integer         :: al
    ! --------------------------------------------
    real(DEVDP)     ::  scp,phi
    real(DEVDP)     ::  bjinv, bkinv, bj2inv, bk2inv
    real(DEVDP)     ::  rji(3),rjk(3),rkl(3),rnj(3),rnk(3)
    ! --------------------------------------------------------------------------

    ! calculate rji and rjk
    rji(:) = crd(:,ai) - crd(:,aj)
    rjk(:) = crd(:,ak) - crd(:,aj)
    rkl(:) = crd(:,al) - crd(:,ak)
    rnj(1) =  rji(2)*rjk(3) - rji(3)*rjk(2)
    rnj(2) =  rji(3)*rjk(1) - rji(1)*rjk(3)
    rnj(3) =  rji(1)*rjk(2) - rji(2)*rjk(1)
    rnk(1) = -rjk(2)*rkl(3) + rjk(3)*rkl(2)
    rnk(2) = -rjk(3)*rkl(1) + rjk(1)*rkl(3)
    rnk(3) = -rjk(1)*rkl(2) + rjk(2)*rkl(1)

    bj2inv = 1.0d0/(rnj(1)**2 + rnj(2)**2 + rnj(3)**2 )
    bk2inv = 1.0d0/(rnk(1)**2 + rnk(2)**2 + rnk(3)**2 )
    bjinv = sqrt(bj2inv)
    bkinv = sqrt(bk2inv)

    ! calculate scp and phi
    scp = (rnj(1)*rnk(1)+rnj(2)*rnk(2)+rnj(3)*rnk(3))*(bjinv*bkinv)
    if ( scp .gt.  1.0 ) then
            scp =  1.0
            phi = acos (1.0) ! const
    else if ( scp .lt. -1.0 ) then
            scp = -1.0
            phi = acos (-1.0) ! const
    else
        phi = acos ( scp )
    end if
    if(rjk(1)*(rnj(2)*rnk(3)-rnj(3)*rnk(2)) &
       +rjk(2)*(rnj(3)*rnk(1)-rnj(1)*rnk(3)) &
       +rjk(3)*(rnj(1)*rnk(2)-rnj(2)*rnk(1)) .lt. 0) then
                phi = -phi
    end if
    ffdev_geometry_get_dihedral = phi

end function ffdev_geometry_get_dihedral

! ==============================================================================
! subroutine ffdev_geometry_get_improper
! ==============================================================================

real(DEVDP) function ffdev_geometry_get_improper(crd,ai,aj,ak,al)

    use ffdev_utils
    use ffdev_topology

    implicit none
    real(DEVDP)     :: crd(:,:)
    integer         :: ai
    integer         :: aj
    integer         :: ak
    integer         :: al
    ! --------------------------------------------
    real(DEVDP)     ::  scp,phi
    real(DEVDP)     ::  bjinv, bkinv, bj2inv, bk2inv
    real(DEVDP)     ::  rji(3),rjk(3),rkl(3),rnj(3),rnk(3)
    ! --------------------------------------------------------------------------

    rji(:) = crd(:,ai) - crd(:,aj)
    rjk(:) = crd(:,ak) - crd(:,aj)
    rkl(:) = crd(:,al) - crd(:,ak)

    rnj(1) =  rji(2)*rjk(3) - rji(3)*rjk(2)
    rnj(2) =  rji(3)*rjk(1) - rji(1)*rjk(3)
    rnj(3) =  rji(1)*rjk(2) - rji(2)*rjk(1)
    rnk(1) = -rjk(2)*rkl(3) + rjk(3)*rkl(2)
    rnk(2) = -rjk(3)*rkl(1) + rjk(1)*rkl(3)
    rnk(3) = -rjk(1)*rkl(2) + rjk(2)*rkl(1)

    bj2inv  = 1.0d0/( rnj(1)**2 + rnj(2)**2 + rnj(3)**2)
    bk2inv  = 1.0d0/( rnk(1)**2 + rnk(2)**2 + rnk(3)**2)
    bjinv = sqrt(bj2inv)
    bkinv = sqrt(bk2inv)

    scp = (rnj(1)*rnk(1)+rnj(2)*rnk(2)+rnj(3)*rnk(3))*(bjinv*bkinv)
    if ( scp .gt.  1.0d0 ) then
        scp =  1.0d0
    else if ( scp .lt. -1.0d0 ) then
        scp = -1.0d0
    end if
    phi = acos ( scp )
    if(rjk(1)*(rnj(2)*rnk(3)-rnj(3)*rnk(2)) &
        +rjk(2)*(rnj(3)*rnk(1)-rnj(1)*rnk(3)) &
        +rjk(3)*(rnj(1)*rnk(2)-rnj(2)*rnk(1)) &
        .lt. 0) then
              phi = -phi
    end if
    ffdev_geometry_get_improper = phi

end function ffdev_geometry_get_improper

!===============================================================================
! Function:  ffdev_geometry_get_dihedral_deviation
! it consider periodicity of torsion
!===============================================================================

real(DEVDP) function ffdev_geometry_get_dihedral_deviation(value1,value2)

    implicit none
    real(DEVDP)     :: value1
    real(DEVDP)     :: value2
    ! --------------------------------------------
    real(DEVDP)     :: minv,maxv,vec
    ! --------------------------------------------------------------------------

    minv = -DEV_PI
    maxv =  DEV_PI

    if( abs(value1-value2) .lt. 0.5d0*(maxv-minv) ) then
        ffdev_geometry_get_dihedral_deviation = value1 - value2
        return
    else
        ! get vector
        vec = value1 - value2
        ! shift to box center
        vec = vec + 0.5d0*(maxv+minv)
        ! image as point
        vec = vec - (maxv-minv)*floor((vec-minv)/(maxv-minv))
        ! return vector back
        ffdev_geometry_get_dihedral_deviation = vec - 0.5d0*(maxv+minv)

        ! debug
        ! write(PMF_DEBUG,*) 'get_deviation:',value1,value2,get_deviation
    end if

end function ffdev_geometry_get_dihedral_deviation

! ==============================================================================
! Allocate restraint derivatives only for callers that request them.
! ==============================================================================

subroutine ffdev_geometry_reset_rst_gradient(geo)

    implicit none
    type(GEOMETRY) :: geo

    if( .not. associated(geo%rst_grd) ) allocate(geo%rst_grd(3,geo%natoms))
    geo%rst_grd = 0.0d0

end subroutine ffdev_geometry_reset_rst_gradient

! ==============================================================================
! subroutine ffdev_geometry_get_rst_penalty
! including gradient
! ==============================================================================

subroutine ffdev_geometry_get_rst_penalty(geo)

    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: i
    ! --------------------------------------------------------------------------

    ! reset penalty
    call ffdev_geometry_reset_rst_gradient(geo)
    geo%rst_energy = 0.0d0

    do i=1,geo%nrst
        select case(trim(geo%rst(i)%cvtype))
            case('B')
                call ffdev_geometry_get_bond_penalty(geo,i)
            case('A')
                call ffdev_geometry_get_angle_penalty(geo,i)
            case('D')
                call ffdev_geometry_get_torsion_penalty(geo,i)
            case default
                call ffdev_utils_exit(DEV_ERR,1,'Unsupported CV in ffdev_geometry_get_rst_penalty!')
        end select
    end do

end subroutine ffdev_geometry_get_rst_penalty

! ==============================================================================
! subroutine ffdev_geometry_rst_driving_init
! ==============================================================================

subroutine ffdev_geometry_rst_driving_init(geo)

    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: i
    ! --------------------------------------------------------------------------

    ! get current - initial RST value
    call ffdev_geometry_get_rst_values(geo)

    ! setup start and stop values
    do i=1,geo%nrst
        geo%rst(i)%start_value = geo%rst(i)%value
        geo%rst(i)%stop_value = geo%rst(i)%trg_value
    end do

end subroutine ffdev_geometry_rst_driving_init

! ==============================================================================
! subroutine ffdev_geometry_rst_driving
! ==============================================================================

subroutine ffdev_geometry_rst_driving(geo,istep,totsteps)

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
                call ffdev_utils_exit(DEV_ERR,1,'Unsupported CV in ffdev_geometry_rst_driving!')
        end select

        geo%rst(i)%trg_value = geo%rst(i)%start_value +  diff * real(istep,DEVDP) / real(totsteps,DEVDP)
    end do

end subroutine ffdev_geometry_rst_driving

! ==============================================================================
! subroutine ffdev_geometry_get_rst_penalty_only
! without gradient
! ==============================================================================

subroutine ffdev_geometry_get_rst_penalty_only(geo)

    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: i
    real(DEVDP)     :: actv,tv,dev
    ! --------------------------------------------------------------------------

    ! reset penalty
    geo%rst_energy = 0.0d0

    call ffdev_geometry_get_rst_values(geo)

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
                call ffdev_utils_exit(DEV_ERR,1,'Unsupported CV in ffdev_geometry_get_rst_penalty_only!')
        end select
    end do

end subroutine ffdev_geometry_get_rst_penalty_only

! ==============================================================================
! subroutine ffdev_geometry_get_rst_penalty_num
! ==============================================================================

subroutine ffdev_geometry_get_rst_penalty_num(geo)

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------------------------------------
    type(GEOMETRY)  :: tmp_geo
    real(DEVDP)     :: d,ene1,ene2
    integer         :: i,j
    ! --------------------------------------------------------------------------

    d = 5.0d-4  ! differentiation parameter

    call ffdev_geometry_reset_rst_gradient(geo)

    ! calculate base penalty
    call ffdev_geometry_get_rst_penalty_only(geo)

    ! init temporary geometry object
    call ffdev_geometry_init(tmp_geo)
    call ffdev_geometry_copy(tmp_geo,geo)

    ! gradient by numerical differentiation
    do i=1,geo%natoms
        do j=1,3
            ! left
            tmp_geo%crd(j,i) = geo%crd(j,i) + d
            call ffdev_geometry_get_rst_penalty_only(tmp_geo)
            ene1 = tmp_geo%rst_energy

            ! right
            tmp_geo%crd(j,i) = geo%crd(j,i) - d
            call ffdev_geometry_get_rst_penalty_only(tmp_geo)
            ene2 = tmp_geo%rst_energy

            ! gradient
            geo%rst_grd(j,i) = 0.5d0*(ene1-ene2)/d

            ! move back
            tmp_geo%crd(j,i) = geo%crd(j,i)
        end do
    end do

    ! release temporary geometry object
    call ffdev_geometry_destroy(tmp_geo)

end subroutine ffdev_geometry_get_rst_penalty_num

! ==============================================================================
! function ffdev_geometry_get_rst_values
! ==============================================================================

subroutine ffdev_geometry_get_rst_values(geo)

    use ffdev_utils

    implicit none
    type(GEOMETRY)  :: geo
    ! --------------------------------------------
    integer         :: i
    ! --------------------------------------------------------------------------

    do i=1,geo%nrst
        geo%rst(i)%value = ffdev_geometry_cv_value(geo%crd,geo%rst(i))
    end do

end subroutine ffdev_geometry_get_rst_values

! ==============================================================================

real(DEVDP) function ffdev_geometry_cv_value(crd,rst) result(value)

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
                call ffdev_utils_exit(DEV_ERR,1,'Unsupported CV in ffdev_geometry_cv_value!')
        end select
    end associate

end function ffdev_geometry_cv_value

! ==============================================================================
! subroutine ffdev_geometry_rstsum
! ==============================================================================

subroutine ffdev_geometry_rstsum(unid,geo,drvmod)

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

    call ffdev_geometry_get_rst_values(geo)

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
                call ffdev_utils_exit(DEV_ERR,1,'Unsupported CV in ffdev_geometry_rstsum!')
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

end subroutine ffdev_geometry_rstsum

! ==============================================================================
! subroutine ffdev_geometry_get_bond_penalty
! ==============================================================================

subroutine ffdev_geometry_get_bond_penalty(geo,cvidx)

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

end subroutine ffdev_geometry_get_bond_penalty

! ==============================================================================
! subroutine ffdev_geometry_get_angle_penalty
! ==============================================================================

subroutine ffdev_geometry_get_angle_penalty(geo,cvidx)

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

end subroutine ffdev_geometry_get_angle_penalty

! ==============================================================================
! subroutine ffdev_geometry_get_angle_penalty
! ==============================================================================

subroutine ffdev_geometry_get_torsion_penalty(geo,cvidx)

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

end subroutine ffdev_geometry_get_torsion_penalty

! ------------------------------------------------------------------------------

end module ffdev_geometry
