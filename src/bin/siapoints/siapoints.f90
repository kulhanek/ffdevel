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

program siapoints
    use ffdev_siapoints_dat
    use ffdev_siapoints_control
    use ffdev_sizes
    use ffdev_constants
    use ffdev_variables
    use ffdev_utils
    use prmfile
    use ffdev_targetset_control, only: ffdev_targetset_ctrl,set_records
    use ffdev_targetset_dat, only: sets,nsets
    use ffdev_targetset, only: ffdev_targetset_init_pts
    use ffdev_parameters, only: ffdev_parameters_init,ffdev_parameters_to_tops
    use ffdev_parameters_dat, only: params,nparams
    use ffdev_parameters_control, only: ffdev_parameters_ctrl_identities,ffdev_parameters_ctrl_realms
    use ffdev_sia_core
    use ffdev_sia_dat
    use ffdev_sia_analysis, only: ffdev_sia_spectrum
    use ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_positive_inf
    implicit none

    type(PRMFILE_TYPE) :: fin
    type(set_records),allocatable :: records(:)
    type(SIA_TYPE) :: sia
    character(MAX_PATH) :: control
    integer :: i,m,n,metrics_unit,stat
    logical :: exists
    ! active(:m) maps the current design back to the original point IDs.
    integer,allocatable :: active(:)
    logical,allocatable :: fixed(:)
    real(DEVDP),allocatable :: weights(:)

    call get_command_argument(1,control)
    if( command_argument_count() /= 1 .or. trim(control) == '--help' ) then
        write(*,'(a)') 'Usage: siapoints control.in'
        write(*,'(a)') 'Use [files] and [control] in {MAIN}, plus a {TARGETS} group.'
        if( trim(control) == '--help' ) stop
        stop 1
    end if

    call ffdev_utils_header('SIA Points')
    call prmfile_init(fin)
    if( .not. prmfile_read(fin,control) ) call fail('Cannot read '//trim(control))
    if( .not.prmfile_open_group(fin,'MAIN') ) call fail('Missing {MAIN} group')
    call ffdev_siapoints_ctrl_files(fin)
    call ffdev_siapoints_ctrl_control(fin)
    call ffdev_targetset_ctrl(fin,.false.,records)
    if( prmfile_count_ulines(fin,'TARGETS') /= 0 ) call fail('Unprocessed TARGETS lines')
    if( count(.not.sets(:)%isref) /= 1 ) call fail('Specify one candidate SET plus optional reference sets')
    call ffdev_parameters_init()
    call ffdev_targetset_init_pts()
    if( .not.prmfile_open_group(fin,'MAIN') ) call fail('Cannot reopen {MAIN}')
    call ffdev_parameters_ctrl_identities(fin)
    if( prmfile_open_section(fin,'parameters') ) then
        call ffdev_parameters_ctrl_realms(fin)
    else
        params(:nparams)%enabled = .true.
    end if
    if( prmfile_count_ulines(fin,'MAIN') /= 0 ) call fail('Unprocessed MAIN lines')
    call prmfile_clear(fin)
    call ffdev_parameters_to_tops()
    call ffdev_sia_init(sia)
    n = size(sia%ids)
    if( n == 0 ) call fail('No active independent parameters')
    do i=1,nsets
        if( .not.sets(i)%isref ) exit
    end do
    inquire(file=PointsName,exist=exists)
    if( exists ) call fail('Output file exists '//trim(PointsName))
    call build_rows(i)
    open(newunit=metrics_unit,file=MetricsName,status='new',action='write',iostat=stat)
    if( stat /= 0 ) call fail('Cannot create new metrics file '//trim(MetricsName))
    call reduce(i)
    close(metrics_unit)
    call save_points(i)
    call ffdev_utils_footer('SIA Points')

contains

subroutine fail(message)
    character(*) :: message
    call ffdev_utils_exit(DEV_ERR,1,message)
end subroutine

subroutine build_rows(s)
    integer :: s,j,k,r,last
    real(DEVDP) :: grad(nparams),ref(nparams)

    m = sets(s)%ngeos
    if( FinalSize > m ) call fail('finalsize exceeds the input point count')
    allocate(active(m),fixed(m),weights(m))
    ref = 0
    do k=1,sets(s)%nrefs
        r = sets(s)%refs(k)
        call ffdev_sia_energy_row(sets(r)%top,sets(r)%geo(1),grad)
        ref = ref+grad
    end do
    do j=1,m
        active(j) = j
        associate(path => records(s)%point(j)%path,g => sets(s)%geo(j))
            last = len(path)
            fixed(j) = KeepBase .and. path(max(1,last-8):) == '-base.pts'
            weights(j) = g%weight
            if( .not.ieee_is_finite(g%weight) ) call fail('Nonfinite weight')
            if( g%weight < 0 ) call fail('Negative weight')
            call ffdev_sia_energy_row(sets(s)%top,g,grad,ref,sqrt(g%weight))
            call ffdev_sia_add_block(sia,reshape(grad,[1,nparams]),s,j)
        end associate
    end do
    if( FinalSize < count(fixed) ) call fail('finalsize is smaller than the protected base point count')
    if( .not.all(ieee_is_finite(sia%jac(:m,:))) ) call fail('Nonfinite energy derivatives')
    write(DEV_OUT,'(a,i0,a,i0)') '# Parameters = ',n,'  Protected points = ',count(fixed)
end subroutine

subroutine reduce(s)
    integer,intent(in) :: s
    integer :: baseline,order
    integer,allocatable :: counts(:)
    character(24),allocatable :: labels(:)
    type(SIA_BLOCK) :: block(1)
    type(SIA_SPECTRUM) :: fit
    integer :: goal,info,r,k,j,p
    real(DEVDP) :: total,h,t,condition
    real(DEVDP),allocatable :: u(:,:),score(:),v(:)
    logical,allocatable :: free(:)

    character(*),parameter :: columns = 'points rank weak sigma_max sigma_min condition log_pseudodet'
    character(160) :: row

    ! genpoints adds one restraint per perturbation. Keep the original
    ! baseline and all columns even when a class disappears during reduction.
    baseline = minval(sets(s)%geo(:m)%nrst)
    allocate(counts(0:maxval(sets(s)%geo(:m)%nrst)-baseline))
    allocate(labels(0:ubound(counts,1)))
    counts = 0
    do j=1,m
        order = sets(s)%geo(j)%nrst-baseline
        counts(order) = counts(order)+1
    end do
    labels(0) = 'base'
    if( ubound(labels,1) >= 1 ) labels(1) = 'single'
    if( ubound(labels,1) >= 2 ) labels(2) = 'double'
    if( ubound(labels,1) >= 3 ) labels(3) = 'triple'
    do k=4,ubound(labels,1)
        write(labels(k),'(a,i0)') 'pert_',k
    end do
    write(DEV_OUT,'(a,i0)') '# Base restraint count = ',baseline
    write(DEV_OUT,'(a,*(1x,a))') '# SIA '//columns,(trim(labels(k)),k=0,ubound(labels,1))
    write(metrics_unit,'(a,*(1x,a))') '# '//columns,(trim(labels(k)),k=0,ubound(labels,1))
    goal = m
    do
        total = sum(weights(active(:m)))
        if( total <= 0 ) call fail('Selected points have zero total weight')
        block(1)%rows = sia%jac(active(:m),:)/sqrt(total)
        call ffdev_sia_spectrum(block,fit,info)
        if( info /= 0 ) call fail('Energy SVD failed')
        r = fit%rank
        if( m == goal ) then
            associate(d => fit%sigma)
                condition = ieee_value(0.0d0,ieee_positive_inf)
                if( r == n ) condition = d(1)/d(n)
                write(row,'(3(1x,i0),4(1x,es19.10e3))') m,r,count(d(:r)<=SIA_WEAK_RATIO*d(1)), &
                    d(1),d(n),condition,2*sum(log(d(:r)))
                write(DEV_OUT,'(2a,*(1x,i0))') 'SIA',trim(row),counts
                write(metrics_unit,'(a,*(1x,i0))') trim(row),counts
            end associate
            if( m == FinalSize ) exit
            goal = max(FinalSize,m-BatchSize)
        end if

        ! Whiten on the identifiable subspace. Removing row p multiplies the
        ! information determinant there by 1 - leverage(p).
        u = matmul(block(1)%rows,transpose(fit%vt(:r,:)))
        do k=1,r
            u(:,k) = u(:,k)/fit%sigma(k)
        end do
        score = sum(u*u,dim=2)
        ! Discard zero-weight rows first, even when every sensitivity vanishes.
        where( weights(active(:m)) == 0 ) score = -1
        free = .not.fixed(active(:m))
        do while( m > goal )
            p = minloc(score(:m),dim=1,mask=free(:m))
            h = score(p)
            ! If rank loss is unavoidable, retain the largest information
            ! volume in the lower dimension, then rebuild the whitening.
            if( h >= 1-sqrt(epsilon(h)) ) then
                score(:m) = 0
                do k=1,r
                    score(:m) = score(:m)+(u(:m,k)/fit%sigma(k))**2
                end do
                p = maxloc(score(:m),dim=1,mask=free(:m))
            end if
            v = u(p,:)
            order = sets(s)%geo(active(p))%nrst-baseline
            counts(order) = counts(order)-1
            active(p) = active(m)
            free(p) = free(m)
            u(p,:) = u(m,:)
            score(p) = score(m)
            m = m-1
            if( m == goal .or. h >= 1-sqrt(epsilon(h)) ) exit

            ! Apply (I - v v^T)^(-1/2) and update all leverages.
            t = sqrt(1-max(h,0.0d0))
            do j=1,m
                h = dot_product(u(j,:),v)/t
                score(j) = score(j)+h*h
                u(j,:) = u(j,:)+v*(h/(1+t))
            end do
        end do
    end do
end subroutine

subroutine save_points(s)
    integer :: s,j,inp,out,stat
    logical :: selected(size(active))
    character(:),allocatable :: path,buffer

    selected = .false.
    selected(active(:m)) = .true.
    open(newunit=out,file=PointsName,status='new',access='stream',form='unformatted',action='write',iostat=stat)
    if( stat /= 0 ) call fail('Cannot create new output file '//trim(PointsName))
    path = ''
    do j=1,size(active)
        if( .not.selected(j) ) cycle
        associate(rec => records(s)%point(j))
            if( path /= rec%path ) then
                if( len(path) > 0 ) close(inp)
                path = rec%path
                open(newunit=inp,file=path,status='old',access='stream',form='unformatted',action='read')
            end if
            if( rec%after <= rec%first ) call fail('Invalid record in '//path)
            allocate(character(rec%after-rec%first) :: buffer)
            read(inp,pos=rec%first) buffer
            write(out) buffer
            if( buffer(len(buffer):) /= new_line('a') ) write(out) new_line('a')
            deallocate(buffer)
        end associate
    end do
    close(inp)
    close(out)
end subroutine

end program siapoints
