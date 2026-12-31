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
    use ffdev_targetset_dat, only: sets,nsets,SaveSumLogs
    use ffdev_targetset, only: ffdev_targetset_init_pts
    use ffdev_parameters, only: ffdev_parameters_init,ffdev_parameters_to_tops
    use ffdev_parameters_dat, only: params,nparams
    use ffdev_parameters_control, only: ffdev_parameters_ctrl_identities,ffdev_parameters_ctrl_realms
    use ffdev_sia_core
    use ffdev_sia_dat
    use ffdev_sia_analysis, only: ffdev_sia_spectrum
    use ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_positive_inf,ieee_quiet_nan

    implicit none

    type(PRMFILE_TYPE)              :: fin
    type(set_records),allocatable   :: records(:)
    type(SIA_TYPE)                  :: sia
    character(MAX_PATH)             :: control
    integer                         :: m,n,metrics_unit,stat,nbase
    integer                         :: parameters_unit,lowest
    ! active(:m) maps the current design back to the original point IDs.
    integer,allocatable             :: active(:),restraints(:),offset_group(:)
    logical,allocatable             :: fixed(:)
    real(DEVDP),allocatable         :: weights(:)
    ! --------------------------------------------------------------------------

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
    if( .not. prmfile_open_group(fin,'MAIN') ) call fail('Missing {MAIN} group')
    call ffdev_siapoints_ctrl_files(fin)
    call ffdev_siapoints_ctrl_control(fin)

    ! SIA point selection does not generate penalty logs
    SaveSumLogs = .false.
    call ffdev_targetset_ctrl(fin,.false.,records)
    if( prmfile_count_ulines(fin,'TARGETS') /= 0 ) call fail('Unprocessed TARGETS lines')

    call ffdev_parameters_init()
    call ffdev_targetset_init_pts()

    if( .not. prmfile_open_group(fin,'MAIN') ) call fail('Cannot reopen {MAIN}')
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

    call build_rows()
    call create_points_dir()
    open(newunit=metrics_unit,file=MetricsName,status='replace',action='write',iostat=stat)
    if( stat /= 0 ) call fail('Cannot open metrics file '//trim(MetricsName))

    if( len_trim(ParametersName) > 0 ) then
        open(newunit=parameters_unit,file=ParametersName,status='replace',action='write',iostat=stat)
        if( stat /= 0 ) call fail('Cannot open parameters file '//trim(ParametersName))
    end if

    call reduce()
    if( len_trim(ParametersName) > 0 ) close(parameters_unit)
    close(metrics_unit)
    call save_points()
    call ffdev_utils_footer('SIA Points')

contains

! ==============================================================================
! subroutine fail
! ==============================================================================

subroutine fail(message)

    implicit none
    character(*)    :: message
    ! --------------------------------------------------------------------------

    call ffdev_utils_exit(DEV_ERR,1,message)

end subroutine fail

! ==============================================================================
! subroutine build_rows
! Build global energy rows and record membership in the base and offset groups.
! ==============================================================================

subroutine build_rows()

    implicit none
    integer         :: s,j,k,r,id,first
    real(DEVDP)     :: grad(nparams),ref(nparams)
    ! --------------------------------------------------------------------------

    ! Rows are appended in SET order, so the first nbase rows define the base.
    first = findloc(sets(:)%isref,.false.,dim=1)
    if( first == 0 ) call fail('No non-reference SET')
    nbase = sets(first)%ngeos
    m = sum(sets(:)%ngeos,mask=.not. sets(:)%isref)
    if( m == 0 ) call fail('No candidate points')
    if( FinalSize > m ) call fail('finalsize exceeds the input point count')
    if( FinalSize < 0 ) then
        FinalSize = nbase
        if( FinalSize == 0 ) call fail('The base SET is empty')
        write(DEV_OUT,'(a,i0)') 'Resolved finalsize from base points    = ',FinalSize
    end if

    allocate(active(m),fixed(m),weights(m),restraints(m),offset_group(m))
    do s=1,nsets
        if( sets(s)%isref ) cycle

        ! A constant reference cancels only when centering each SET separately.
        ref = 0.0d0
        if( ReferenceMode /= REF_CENTERED ) then
            do k=1,sets(s)%nrefs
                r = sets(s)%refs(k)
                call ffdev_sia_energy_row(sets(r)%top,sets(r)%geo(1),grad)
                ref = ref+grad
            end do
        end if

        do j=1,sets(s)%ngeos
            id = sia%nrows+1
            active(id) = id
            fixed(id) = KeepBase .and. s == first
            offset_group(id) = merge(s,1,ReferenceMode == REF_CENTERED)
            associate(g => sets(s)%geo(j))
                restraints(id) = g%nrst
                weights(id) = g%weight
                if( .not. ieee_is_finite(g%weight) ) call fail('Nonfinite weight')
                if( g%weight < 0 ) call fail('Negative weight')
                call ffdev_sia_energy_row(sets(s)%top,g,grad,ref)
                call ffdev_sia_add_block(sia,reshape(grad,[1,nparams]),s,j)
            end associate
        end do
    end do

    if( FinalSize < count(fixed) ) call fail('finalsize is smaller than the protected base point count')
    if( .not. all(ieee_is_finite(sia%jac(:m,:))) ) call fail('Nonfinite energy derivatives')
    
    write(DEV_OUT,'(/,a,i0,a,i0)') '# Parameters = ',n,'  Protected points = ',count(fixed)
    write(DEV_OUT,'(a,i0)') '# Base points = ',nbase

end subroutine build_rows

! ==============================================================================
! subroutine design_spectrum
! Form weighted block rows for global point ids with weights w and return their SVD in fit.
! ==============================================================================

subroutine design_spectrum(ids,w,block,fit)

    implicit none
    integer,intent(in)              :: ids(:)
    real(DEVDP),intent(in)          :: w(:)
    type(SIA_BLOCK),intent(out)     :: block(1)
    type(SIA_SPECTRUM),intent(out)  :: fit
    ! -------------------------------------------
    integer                         :: j,k,g,info
    integer                         :: group(size(ids)),anchor(nsets)
    real(DEVDP)                     :: avg(nsets),total(nsets)
    ! --------------------------------------------------------------------------

    block(1)%rows = sia%jac(ids,:)
    if( ReferenceMode /= REF_EXPLICIT ) then
        ! Anchor each offset at an observed row so constant columns cancel exactly.
        group = offset_group(ids)
        anchor = 0
        total = 0.0d0
        do j=1,size(ids)
            g = group(j)
            if( anchor(g) == 0 ) anchor(g) = j
            if( w(j) > w(anchor(g)) ) anchor(g) = j
            total(g) = total(g)+w(j)
        end do

        ! Recompute weighted offsets for the current subset, including trial designs.
        do k=1,n
            associate(col => block(1)%rows(:,k))
                col = col-col(anchor(group))
                avg = 0.0d0
                do j=1,size(ids)
                    g = group(j)
                    avg(g) = avg(g)+w(j)*col(j)
                end do
                where( total > 0.0d0 ) avg = avg/total
                col = col-avg(group)
            end associate
        end do
    end if

    do k=1,n
        block(1)%rows(:,k) = block(1)%rows(:,k)*sqrt(w)
    end do
    call ffdev_sia_spectrum(block,fit,info)
    if( info /= 0 ) call fail('Energy SVD failed')

end subroutine design_spectrum

! ==============================================================================
! subroutine report_base
! Report the first SET using full_block and full when possible. Return its minimum
! singular value base_min, total base_weight and parameter deviations sd.
! ==============================================================================

subroutine report_base(full_block,full,base_min,base_weight,sd)

    implicit none
    type(SIA_BLOCK),intent(in)      :: full_block
    type(SIA_SPECTRUM),intent(in)   :: full
    real(DEVDP),intent(out)         :: base_min,base_weight
    real(DEVDP),allocatable,intent(out) :: sd(:)
    ! -------------------------------------------
    type(SIA_TYPE)                  :: report
    type(SIA_BLOCK)                 :: block(1)
    type(SIA_SPECTRUM)              :: base
    integer,allocatable             :: ids(:)
    ! --------------------------------------------------------------------------

    base_weight = 0.0d0
    base_min = 0.0d0
    ids = pack(active(:nbase),weights(:nbase) > 0.0d0)
    if( size(ids) == 0 ) then
        write(DEV_OUT,'(a)') '# Base SIA unavailable. No base geometries with positive weight.'
        return
    end if

    ! Evaluate the original base independently of the remaining SETs.
    base_weight = sum(weights(ids))
    report%ids = sia%ids
    report%nrows = size(ids)
    if( size(ids) == m ) then
        report%jac = full_block%rows
        sd = full%sd
        if( full%rank == n ) base_min = full%sigma(n)
    else
        call design_spectrum(ids,weights(ids),block,base)
        call move_alloc(block(1)%rows,report%jac)
        call move_alloc(base%sd,sd)
        if( base%rank == n ) base_min = base%sigma(n)
    end if
    call ffdev_sia_report(report,'Base energy ('//trim(REF_NAMES(ReferenceMode))//')',base_weight)

end subroutine report_base

! ==============================================================================
! subroutine report_parameters
! ==============================================================================

subroutine report_parameters(rows,sd,total,base_ism,values)

    implicit none
    real(DEVDP),intent(in)              :: rows(:,:),sd(:),total,base_ism(:)
    real(DEVDP),intent(out)             :: values(4,n)
    ! -------------------------------------------
    integer                             :: j
    real(DEVDP)                         :: length,vif,ism,isg
    character(4)                        :: id
    ! --------------------------------------------------------------------------

    if( m == size(active) .and. len_trim(ParametersName) > 0 ) then
        write(parameters_unit,'(a,a15)',advance='no') '#','points'
        do j=1,n
            write(id,'(i4.4)') sia%ids(j)
            write(parameters_unit,'(4(1x,a16))',advance='no') 'L2Norm['//id//']','VIF['//id//']', &
                                                            'ISM['//id//']','ISG['//id//']'
        end do
        write(parameters_unit,'()')
        write(parameters_unit,'(a,i15,*(1x,i16))') '#',(j,j=1,1+4*n)
        write(parameters_unit,'(a,*(1x,a))') '# --------------',('----------------',j=1,4*n)
    end if

    do j=1,n
        ! The unnormalized independent sensitivity is the reciprocal of the SVD standard deviation.
        length = norm2(rows(:,j))
        vif = ieee_value(0.0d0,ieee_positive_inf)
        ism = 0.0d0
        if( sd(j) > 0.0d0 ) then
            vif = max(1.0d0,(length*sd(j))**2)
            ism = length/sqrt(total)/sqrt(vif)
        end if
        isg = ieee_value(0.0d0,ieee_quiet_nan)
        if( base_ism(j) > 0.0d0 ) isg = ism/base_ism(j)
        values(:,j) = [length/sqrt(total),vif,ism,isg]
    end do
    if( len_trim(ParametersName) > 0 ) write(parameters_unit,'(i16,*(1x,es16.8e3))') m,values

end subroutine report_parameters

! ==============================================================================
! subroutine report_comparison
! ==============================================================================

subroutine report_comparison(base_ism,ism,isg)

    implicit none
    real(DEVDP),intent(in)      :: base_ism(:),ism(:),isg(:)
    ! -------------------------------------------
    integer                     :: j
    character(12)               :: gain
    character(7)                :: log_gain
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(/,a)') '# Independent Sensitivity Comparison'
    write(DEV_OUT,'(a)') '# ISG = ISM(New) / ISM(Base)'
    write(DEV_OUT,'(a)') '# ISG > 1 indicates improvement.'
    write(DEV_OUT,'(a,3(2x,a12),2x,a7)') SIA_HEADER,'ISM(Base)','ISM(New)','ISG','logISG'
    write(DEV_OUT,'(a)') SIA_RULE//repeat('  ------------',3)//'  -------'
    do j=1,n
        log_gain = '-'
        if( base_ism(j) > 0.0d0 .and. ism(j) > 0.0d0 ) then
            write(gain,'(es12.4)') isg(j)
            write(log_gain,'(f7.2)') log10(isg(j))
        else if( base_ism(j) > 0.0d0 ) then
            gain = 'Lost'
        else if( ism(j) > 0.0d0 ) then
            gain = 'New'
        else
            gain = 'NA'
        end if
        write(DEV_OUT,'(a,2(2x,es12.4),2(2x,a))') ffdev_sia_parameter_label(sia%ids(j)), &
            base_ism(j),ism(j),adjustr(gain),adjustr(log_gain)
    end do

end subroutine report_comparison

! ==============================================================================
! subroutine reduce
! Reduce the global design to FinalSize and report each requested batch.
! ==============================================================================

subroutine reduce()

    implicit none
    type(SIA_TYPE)              :: selected
    real(DEVDP),allocatable     :: base_sd(:)
    real(DEVDP)                 :: base_weight,base_ism(n),values(4,n)
    integer                     :: order
    integer,allocatable         :: counts(:)
    character(24),allocatable   :: labels(:)
    type(SIA_BLOCK)             :: block(1)
    type(SIA_SPECTRUM)          :: fit
    integer                     :: goal,r,k,j
    real(DEVDP)                 :: total,condition,base_min,eta_e,eta_w
    real(DEVDP),allocatable     :: w(:)
    real(DEVDP)                 :: initial_min,sigma_min,logdet,retention
    character(*),parameter      :: captions = '(a,1x,a5,3(1x,a12),1x,a10,2(1x,a12),*(1x,a6))'
    character(*),parameter      :: file_captions = '(a,1x,a5,6(1x,a16),*(1x,a6))'
    ! --------------------------------------------------------------------------

    ! Keep the same restraint columns throughout reduction.
    lowest = minval(restraints)
    allocate(counts(0:maxval(restraints)-lowest))
    allocate(labels(0:ubound(counts,1)))
    counts = 0
    do j=1,m
        order = restraints(j)-lowest
        counts(order) = counts(order)+1
    end do
    do k=0,ubound(labels,1)
        write(labels(k),'(a,i0)') 'R',lowest+k
    end do

    goal = m
    do
        w = weights(active(:m))
        total = sum(w)
        if( total <= 0 ) call fail('Selected points have zero total weight')
        call design_spectrum(active(:m),w,block,fit)
        if( m == size(active) ) then
            call report_base(block(1),fit,base_min,base_weight,base_sd)
            base_ism = 0.0d0
            if( allocated(base_sd) ) then
                where( base_sd > 0.0d0 ) base_ism = 1.0d0/(base_sd*sqrt(base_weight))
            end if
            
            write(DEV_OUT,'(/,a)') '# Training Set Reduction'
            write(DEV_OUT,captions) '# Points','Rank','SigmaMin','Condition','LogDet','R_E','Eta_E','Eta_W', &
                                    (trim(labels(k)),k=0,ubound(labels,1))
            write(DEV_OUT,captions) '# ------','-----','------------','------------','------------','----------', &
                                    '------------','------------',('------',k=1,size(counts))
            write(metrics_unit,file_captions) '# Points','Rank','SigmaMin','Condition','LogDet','R_E','Eta_E','Eta_W', &
                                              (trim(labels(k)),k=0,ubound(labels,1))
            write(metrics_unit,'(a,i6,1x,i5,6(1x,i16),*(1x,i6))') '# ',(k,k=1,8+size(counts))
            write(metrics_unit,file_captions) '# ------','-----',('----------------',k=1,6), &
                                              ('------',k=1,size(counts))
        end if
        r = fit%rank

        if( m == goal ) then
            associate(d => fit%sigma)
                condition = ieee_value(0.0d0,ieee_positive_inf)
                sigma_min = 0
                logdet = -condition
                if( r == n ) then
                    sigma_min = d(n)
                    condition = d(1)/sigma_min
                    logdet = 2*sum(log(d(:r)))
                end if
                if( m == size(active) ) initial_min = sigma_min
                retention = ieee_value(0.0d0,ieee_quiet_nan)
                if( initial_min > 0 ) retention = (sigma_min/initial_min)**2

                ! Relative E-efficiency per training point
                eta_e = ieee_value(0.0d0,ieee_quiet_nan)
                if( base_min > 0.0d0 ) then
                    eta_e = (sigma_min/base_min)**2 * &
                            (real(nbase,DEVDP)/m)
                end if

                ! Relative E-efficiency per unit of point weight
                eta_w = ieee_value(0.0d0,ieee_quiet_nan)
                if( base_min > 0.0d0 .and. base_weight > 0.0d0 ) then
                    eta_w = (sigma_min/base_min)**2 * &
                            (base_weight/total)
                end if

                write(DEV_OUT,'(2x,i6,1x,i5,2(1x,es12.3),1x,f12.4,1x,f10.6,2(1x,es12.3),*(1x,i6))') &
                    m,r,sigma_min,condition,logdet,retention,eta_e,eta_w,counts
                write(metrics_unit,'(2x,i6,1x,i5,6(1x,es16.9),*(1x,i6))') &
                    m,r,sigma_min,condition,logdet,retention,eta_e,eta_w,counts
            end associate
            call report_parameters(block(1)%rows,fit%sd,total,base_ism,values)
            if( m == FinalSize ) exit
            goal = max(FinalSize,m-BatchSize)
        end if

        select case(Design)
            case('d-optimal')
                call reduce_d_optimal(counts,goal,w,block(1),fit)
            case('e-optimal')
                call reduce_e_optimal(counts,w,total,block(1),fit)
        end select
    end do

    ! The final spectrum already uses the selected weights and energy offset.
    selected%ids = sia%ids
    selected%nrows = count(w > 0.0d0)
    if( selected%nrows == m ) then
        call move_alloc(block(1)%rows,selected%jac)
    else
        selected%jac = block(1)%rows(pack([(j,j=1,m)],w > 0.0d0),:)
    end if
    call ffdev_sia_report(selected,'Selected energy ('//trim(REF_NAMES(ReferenceMode))//')',total)

    if( allocated(base_sd) ) call report_comparison(base_ism,values(3,:),values(4,:))

end subroutine reduce

! ==============================================================================
! subroutine remove_point
! Remove active position p and decrement its restraint bin in counts.
! ==============================================================================

subroutine remove_point(counts,p)

    implicit none
    integer,intent(in)          :: p
    integer,intent(inout)       :: counts(0:)
    ! -------------------------------------------
    integer                     :: order
    ! --------------------------------------------------------------------------

    order = restraints(active(p))-lowest
    counts(order) = counts(order)-1
    active(p) = active(m)
    m = m-1

end subroutine remove_point

! ==============================================================================
! function group_weights
! Return the total retained weight per offset group for weights w in active order.
! ==============================================================================

function group_weights(w) result(total)

    implicit none
    real(DEVDP),intent(in) :: w(:)
    ! -------------------------------------------
    real(DEVDP)            :: total(nsets)
    integer                :: j,g
    ! --------------------------------------------------------------------------

    total = 0.0d0
    do j=1,size(w)
        g = offset_group(active(j))
        total(g) = total(g)+w(j)
    end do

end function group_weights

! ==============================================================================
! subroutine reduce_d_optimal
! Use block and its SVD fit to reduce toward goal, updating counts and active weights w.
! ==============================================================================

subroutine reduce_d_optimal(counts,goal,w,block,fit)

    implicit none
    integer,intent(in)              :: goal
    integer,intent(inout)           :: counts(0:)
    real(DEVDP),intent(inout)       :: w(:)
    type(SIA_BLOCK),intent(in)      :: block
    type(SIA_SPECTRUM),intent(in)   :: fit
    ! -------------------------------------------
    integer                         :: r,k,j,p,g,removed_group
    real(DEVDP)                     :: total(nsets)
    real(DEVDP)                     :: h,t,removed,shift
    real(DEVDP),allocatable         :: factor(:),u(:,:),score(:),v(:)
    logical                         :: centered
    logical,allocatable             :: free(:)
    ! --------------------------------------------------------------------------

    r = fit%rank
    centered = ReferenceMode /= REF_EXPLICIT
    total = group_weights(w)
    allocate(factor(m),score(m))
    factor = 1

    ! Whiten on the identifiable subspace. Removing row p multiplies the
    ! information determinant there by 1 - leverage(p).
    u = matmul(block%rows,transpose(fit%vt(:r,:)))
    do k=1,r
        u(:,k) = u(:,k)/fit%sigma(k)
    end do
    score(:m) = sum(u*u,dim=2)
    free = .not. fixed(active(:m))

    do while( m > goal )
        ! Refitting the offset increases the rank-one loss by W/(W-w_p).
        if( centered ) then
            factor = 1.0d0
            do j=1,m
                g = offset_group(active(j))
                if( w(j) < total(g) ) factor(j) = total(g)/(total(g)-w(j))
            end do
            score(:m) = score(:m)*factor(:m)
        end if
        where( w(:m) == 0 ) score(:m) = -1
        p = minloc(score(:m),dim=1,mask=free(:m))
        h = score(p)

        ! If rank loss is unavoidable, retain the largest information
        ! volume in the lower dimension, then rebuild the whitening.
        if( h >= 1-sqrt(epsilon(h)) ) then
            score(:m) = 0
            do k=1,r
                score(:m) = score(:m)+(u(:m,k)/fit%sigma(k))**2
            end do
            p = maxloc(score(:m)*factor(:m),dim=1,mask=free(:m))
        end if

        removed_group = offset_group(active(p))
        removed = w(p)
        v = u(p,:)*sqrt(factor(p))
        score(p) = score(m)
        w(p) = w(m)
        free(p) = free(m)
        u(p,:) = u(m,:)
        call remove_point(counts,p)
        if( m == goal .or. h >= 1-sqrt(epsilon(h)) ) exit

        ! Shift to the new weighted mean before applying (I - v v^T)^(-1/2).
        if( centered ) then
            g = removed_group
            if( removed >= total(g) ) exit
            shift = sqrt(removed/total(g))/sqrt(total(g)-removed)
            total(g) = total(g)-removed
        end if
        t = sqrt(1-max(h,0.0d0))
        do j=1,m
            if( centered .and. offset_group(active(j)) == removed_group ) u(j,:) = u(j,:)+v*(sqrt(w(j))*shift)
            h = dot_product(u(j,:),v)/t
            u(j,:) = u(j,:)+v*(h/(1+t))
            if( centered ) then
                score(j) = dot_product(u(j,:),u(j,:))
            else
                score(j) = score(j)+h*h
            end if
        end do
    end do

end subroutine reduce_d_optimal

! ==============================================================================
! subroutine reduce_e_optimal
! Remove one point using block, its SVD fit, weights w and their total. Update counts.
! ==============================================================================

subroutine reduce_e_optimal(counts,w,total,block,fit)

    implicit none
    integer,intent(inout)           :: counts(0:)
    real(DEVDP),intent(in)          :: w(:),total
    type(SIA_BLOCK),intent(in)      :: block
    type(SIA_SPECTRUM),intent(in)   :: fit
    ! -------------------------------------------
    integer                         :: r,j,p,best_rank,trial_rank
    real(DEVDP),allocatable         :: ratio(:),loss(:),projection(:)
    real(DEVDP)                     :: lo,hi,mid,h,weak,best,volume,best_volume,tol
    real(DEVDP)                     :: cutoff,logdet,group_total(nsets),mass
    type(SIA_BLOCK)                 :: trial(1)
    type(SIA_SPECTRUM)              :: spectrum
    ! --------------------------------------------------------------------------

    ! Rebuild the SVD after each deletion, independently of reporting frequency.
    r = fit%rank
    p = 0
    group_total = group_weights(w)
    best_rank = -1
    best = 0
    best_volume = 0
    if( r > 0 ) then
        ratio = (fit%sigma(r)/fit%sigma(:r))**2
        logdet = 2*sum(log(fit%sigma(:r)))
        ! The new minimum is bounded below by sigma(r)*sqrt(1-h).
        cutoff = max(sqrt(epsilon(h)),(fit%tol/fit%sigma(r))**2)
    end if
    do j=1,m
        if( fixed(active(j)) ) cycle
        if( w(j) == 0 ) then
            p = j
            exit
        end if
        if( w(j) >= total ) cycle
        if( r == 0 ) then
            p = j
            exit
        end if

        projection = matmul(fit%vt(:r,:),block%rows(j,:))
        loss = (projection/fit%sigma(:r))**2
        ! A singleton offset group has a zero centered row and no refit cost.
        mass = group_total(offset_group(active(j)))
        if( ReferenceMode /= REF_EXPLICIT .and. mass > w(j) ) loss = loss*(mass/(mass-w(j)))
        h = sum(loss)
        if( 1-h <= cutoff ) then
            ! Near unit leverage, subtraction can obscure the remaining rank.
            call design_spectrum([active(:j-1),active(j+1:m)],[w(:j-1),w(j+1:m)],trial,spectrum)
            trial_rank = spectrum%rank
            weak = 0
            if( trial_rank > 0 ) weak = spectrum%sigma(trial_rank)
            volume = 2*sum(log(spectrum%sigma(:trial_rank)))
        else
            ! Bisect the secular equation below the first pole, scaling the
            ! eigenvalue by sigma(r)**2. An unchanged minimum gives lo -> 1.
            lo = 1-h
            hi = 1
            ! Reject candidates below the best minimum before iterating.
            if( best_rank == r ) then
                mid = min(1.0d0,(best/fit%sigma(r))**2)*(1-256*epsilon(h))
                if( sum(loss/(1-mid*ratio)) > 1 ) cycle
                lo = max(lo,mid)
            end if
            do
                mid = (lo+hi)/2
                if( mid == hi .or. mid == lo ) exit
                if( sum(loss/(1-mid*ratio)) > 1 ) then
                    hi = mid
                else
                    lo = mid
                end if
            end do
            trial_rank = r
            weak = fit%sigma(r)*sqrt(lo)
            volume = logdet+log(1-h)
        end if

        ! Preserve rank first, then break ties by log pseudo-determinant.
        tol = 64*epsilon(best)*max(best,weak)
        if( trial_rank < best_rank ) cycle
        if( trial_rank == best_rank ) then
            if( weak < best-tol ) cycle
            if( abs(weak-best) <= tol .and. volume <= best_volume ) cycle
        end if
        p = j
        best_rank = trial_rank
        best = weak
        best_volume = volume
    end do
    if( p == 0 ) call fail('No removable point leaves positive total weight')
    call remove_point(counts,p)

end subroutine reduce_e_optimal

! ==============================================================================
! subroutine create_points_dir
! ==============================================================================

subroutine create_points_dir()

    implicit none
    character(:),allocatable    :: command
    integer                     :: j,status
    ! --------------------------------------------------------------------------

    ! Quote the directory as one shell argument, including embedded apostrophes.
    command = "mkdir -p -- '"
    do j=1,len_trim(PointsDir)
        if( PointsDir(j:j) == "'" ) then
            command = command//"'"//achar(92)//"''"
        else
            command = command//PointsDir(j:j)
        end if
    end do
    call execute_command_line(command//"'",exitstat=status)
    if( status /= 0 ) call fail('Cannot create points directory '//trim(PointsDir))

end subroutine create_points_dir

! ==============================================================================
! function point_path
! ==============================================================================

function point_path(index) result(filename)

    implicit none
    integer,intent(in)          :: index
    ! -------------------------------------------
    character(:),allocatable    :: filename
    character(32)               :: number
    ! --------------------------------------------------------------------------

    write(number,'(i0.6)') index
    filename = trim(PointsDir)//'/siapoints-'//trim(number)//'.pts'

end function point_path

! ==============================================================================
! subroutine save_points
! Copy selected records in original SET and geometry order.
! ==============================================================================

subroutine save_points()

    implicit none
    integer                     :: j,inp,out,stat,saved
    logical                     :: selected(size(active)),exists
    character(:),allocatable    :: path,buffer,filename
    ! --------------------------------------------------------------------------

    selected = .false.
    selected(active(:m)) = .true.
    saved = 0
    path = ''
    do j=1,size(active)
        if( .not. selected(j) ) cycle
        associate(rec => records(sia%source(1,j))%point(sia%source(2,j)))
            if( path /= rec%path ) then
                if( len(path) > 0 ) close(inp)
                path = rec%path
                open(newunit=inp,file=path,status='old',access='stream',form='unformatted',action='read')
            end if

            if( rec%after <= rec%first ) call fail('Invalid record in '//path)
            allocate(character(rec%after-rec%first) :: buffer)
            read(inp,pos=rec%first) buffer

            saved = saved+1
            filename = point_path(saved)
            open(newunit=out,file=filename,status='replace',access='stream',form='unformatted',action='write',iostat=stat)
            if( stat /= 0 ) call fail('Cannot open output file '//filename)
            write(out) buffer
            if( buffer(len(buffer):) /= new_line('a') ) write(out) new_line('a')
            close(out)
            deallocate(buffer)
        end associate
    end do
    close(inp)

    ! A shorter rerun must not leave the tail of the previous sequence.
    do
        saved = saved+1
        filename = point_path(saved)
        inquire(file=filename,exist=exists)
        if( .not. exists ) exit
        open(newunit=out,file=filename,status='old',action='read',iostat=stat)
        if( stat /= 0 ) call fail('Cannot open stale result '//filename)
        close(out,status='delete',iostat=stat)
        if( stat /= 0 ) call fail('Cannot remove stale result '//filename)
    end do

end subroutine save_points

! ==============================================================================

end program siapoints
