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
    use ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_positive_inf,ieee_quiet_nan

    implicit none

    type(PRMFILE_TYPE)              :: fin
    type(set_records),allocatable   :: records(:)
    type(SIA_TYPE)                  :: sia
    character(MAX_PATH)             :: control
    integer                         :: i,m,n,metrics_unit,stat,baseline
    integer                         :: uncertainty_unit
    ! active(:m) maps the current design back to the original point IDs.
    integer,allocatable             :: active(:)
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
    call ffdev_targetset_ctrl(fin,.false.,records)
    if( prmfile_count_ulines(fin,'TARGETS') /= 0 ) call fail('Unprocessed TARGETS lines')
    if( count(.not. sets(:)%isref) /= 1 ) call fail('Specify one candidate SET plus optional reference sets')

    do i=1,nsets
        if( .not. sets(i)%isref ) exit
    end do

    select case(EnergyMode)
        case('absolute')
            ! Use the candidate derivatives as supplied.
        case('relative')
            if( sets(i)%nrefs == 0 ) call fail('energymode relative requires references in the candidate SET')
        case('centered')
            if( nsets /= 1 ) call fail('energymode centered requires exactly one SET')
        case('auto')
            EnergyMode = 'absolute'
            if( sets(i)%nrefs > 0 ) EnergyMode = 'relative'
        case default
            call fail('energymode must be one of auto, absolute, centered, relative')
    end select
    write(DEV_OUT,'(2a)') 'Energy mode (energymode)               = ',trim(EnergyMode)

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

    call build_rows(i)
    call create_points_dir()
    open(newunit=metrics_unit,file=MetricsName,status='replace',action='write',iostat=stat)
    if( stat /= 0 ) call fail('Cannot open metrics file '//trim(MetricsName))

    if( len_trim(UncertaintyName) > 0 ) then
        open(newunit=uncertainty_unit,file=UncertaintyName,status='replace',action='write',iostat=stat)
        if( stat /= 0 ) call fail('Cannot open uncertainty file '//trim(UncertaintyName))
    end if

    call reduce(i)
    if( len_trim(UncertaintyName) > 0 ) close(uncertainty_unit)
    close(metrics_unit)
    call save_points(i)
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
! ==============================================================================

subroutine build_rows(s)

    implicit none
    integer         :: s
    ! -------------------------------------------
    integer         :: j,k,r,last
    real(DEVDP)     :: grad(nparams),ref(nparams)
    ! --------------------------------------------------------------------------

    m = sets(s)%ngeos
    if( FinalSize > m ) call fail('finalsize exceeds the input point count')
    if( m == 0 ) call fail('No candidate points')

    ! genpoints adds one restraint per perturbation. Keep the original
    ! baseline and all columns even when a class disappears during reduction.
    baseline = minval(sets(s)%geo(:m)%nrst)
    if( FinalSize < 0 ) then
        FinalSize = count(sets(s)%geo(:m)%nrst == baseline)
        write(DEV_OUT,'(a,i0)') 'Resolved finalsize from base points    = ',FinalSize
    end if

    allocate(active(m),fixed(m),weights(m))

    ref = 0
    if( EnergyMode == 'relative' ) then
        do k=1,sets(s)%nrefs
            r = sets(s)%refs(k)
            call ffdev_sia_energy_row(sets(r)%top,sets(r)%geo(1),grad)
            ref = ref+grad
        end do
    end if

    do j=1,m
        active(j) = j
        associate(path => records(s)%point(j)%path,g => sets(s)%geo(j))
            last = len(path)
            fixed(j) = KeepBase .and. path(max(1,last-8):) == '-base.pts'
            weights(j) = g%weight
            if( .not. ieee_is_finite(g%weight) ) call fail('Nonfinite weight')
            if( g%weight < 0 ) call fail('Negative weight')
            call ffdev_sia_energy_row(sets(s)%top,g,grad,ref)
            call ffdev_sia_add_block(sia,reshape(grad,[1,nparams]),s,j)
        end associate
    end do

    if( FinalSize < count(fixed) ) call fail('finalsize is smaller than the protected base point count')
    if( .not. all(ieee_is_finite(sia%jac(:m,:))) ) call fail('Nonfinite energy derivatives')
    write(DEV_OUT,'(a,i0,a,i0)') '# Parameters = ',n,'  Protected points = ',count(fixed)

end subroutine build_rows

! ==============================================================================
! subroutine design_spectrum
! ==============================================================================

subroutine design_spectrum(ids,w,block,fit)

    implicit none
    integer,intent(in)              :: ids(:)
    real(DEVDP),intent(in)          :: w(:)
    type(SIA_BLOCK),intent(out)     :: block(1)
    type(SIA_SPECTRUM),intent(out)  :: fit
    ! -------------------------------------------
    integer                         :: p,k,info
    real(DEVDP)                     :: avg,total
    ! --------------------------------------------------------------------------

    total = sum(w)
    block(1)%rows = sia%jac(ids,:)
    p = maxloc(w,dim=1)
    do k=1,n
        associate(col => block(1)%rows(:,k))
            if( EnergyMode == 'centered' ) then
                ! Shift first so constant sensitivities cancel exactly.
                col = col-col(p)
                avg = dot_product(w,col)/total
                col = col-avg
            end if
            col = col*sqrt(w)
        end associate
    end do

    call ffdev_sia_spectrum(block,fit,info)
    if( info /= 0 ) call fail('Energy SVD failed')

end subroutine design_spectrum

! ==============================================================================
! subroutine report_base
! ==============================================================================

subroutine report_base(s,full_block,full,base_min,base_weight,sd)

    implicit none
    integer,intent(in)              :: s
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

    base_min = 0.0d0
    ids = pack(active,sets(s)%geo(:m)%nrst == baseline .and. weights > 0.0d0)
    if( size(ids) == 0 ) then
        write(DEV_OUT,'(a)') '# Base SIA unavailable. No base geometries with positive weight.'
        return
    end if

    ! Center the original base independently of the perturbed geometries.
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
    call ffdev_sia_report(report,'Base energy ('//trim(EnergyMode)//')',base_weight)

end subroutine report_base

! ==============================================================================
! subroutine report_gain
! ==============================================================================

subroutine report_gain(design,sd,base_weight,current,total)

    implicit none
    character(*),intent(in)     :: design
    real(DEVDP),intent(in)      :: sd(:),base_weight,current(:),total
    ! -------------------------------------------
    real(DEVDP)                 :: ratio
    integer                     :: j
    ! --------------------------------------------------------------------------

    write(DEV_OUT,'(/,a)') '# Estimated reduction in parameter uncertainty'
    write(DEV_OUT,'(a)') '# Percentage drop in local standard deviation from the original base to '//design//'.'
    write(DEV_OUT,'(a)') '# Observation weights stay fixed. For fixed penalty weight each design divides by its total weight.'
    write(DEV_OUT,'(a)') '# Negative = increased uncertainty. New = newly identifiable. NA = unidentifiable in this design.'
    write(DEV_OUT,'(a,a25,a21)') SIA_HEADER,'Fixed observation (%)','Fixed penalty (%)'
    write(DEV_OUT,'(a)') SIA_RULE//' ------------------------ --------------------'
    do j=1,n
        if( current(j) < 0.0d0 ) then
            write(DEV_OUT,'(a,a25,a21)') ffdev_sia_parameter_label(sia%ids(j)),'NA','NA'
        else if( sd(j) < 0.0d0 ) then
            write(DEV_OUT,'(a,a25,a21)') ffdev_sia_parameter_label(sia%ids(j)),'New','New'
        else
            ratio = current(j)/sd(j)
            write(DEV_OUT,'(a,es25.8,es21.8)') ffdev_sia_parameter_label(sia%ids(j)), &
                                                   100*(1-ratio),100*(1-ratio*sqrt(total/base_weight))
        end if
    end do
    write(DEV_OUT,*)

end subroutine report_gain

! ==============================================================================
! subroutine report_uncertainty
! ==============================================================================

subroutine report_uncertainty(unit,sd,total)

    implicit none
    integer,intent(in)      :: unit
    real(DEVDP),intent(in)  :: sd(:),total
    ! -------------------------------------------
    integer                 :: j
    real(DEVDP)             :: obs(size(sd))
    character(3)            :: prefix
    ! --------------------------------------------------------------------------

    prefix = ''
    if( unit == DEV_OUT ) prefix = 'SD '
    if( m == size(active) ) then
        write(unit,'(a)') '# Local parameter SD per unit energy noise (obs) or unit normalized penalty scale (pen).'
        write(unit,'(a)') '# Columns use global parameter IDs. Inf denotes an unidentifiable parameter.'
        write(unit,'(a,*(1x,a,i0))') '# '//adjustl(prefix//'points'),('obs_',sia%ids(j),j=1,n),('pen_',sia%ids(j),j=1,n)
    end if

    obs = merge(sd,ieee_value(0.0d0,ieee_positive_inf),sd >= 0.0d0)
    write(unit,'(a,i0,*(1x,es19.10e3))') trim(prefix)//' ',m,obs,obs*sqrt(total)

end subroutine report_uncertainty

! ==============================================================================
! subroutine reduce
! ==============================================================================

subroutine reduce(s)

    implicit none
    integer,intent(in)          :: s
    ! -------------------------------------------
    type(SIA_TYPE)              :: selected
    real(DEVDP),allocatable     :: base_sd(:)
    real(DEVDP)                 :: base_weight
    integer                     :: order,nbase
    integer,allocatable         :: counts(:)
    character(24),allocatable   :: labels(:)
    type(SIA_BLOCK)             :: block(1)
    type(SIA_SPECTRUM)          :: fit
    integer                     :: goal,r,k,j
    real(DEVDP)                 :: total,condition,base_min,eta_e
    real(DEVDP),allocatable     :: w(:)
    real(DEVDP)                 :: initial_min,sigma_min,logdet,log_pseudodet,retention
    character(*),parameter      :: columns = 'points rank weak sigma_max sigma_min condition logdet R_E log_pseudodet eta_E'
    character(192)              :: row
    ! --------------------------------------------------------------------------

    allocate(counts(0:maxval(sets(s)%geo(:m)%nrst)-baseline))
    allocate(labels(0:ubound(counts,1)))
    counts = 0
    do j=1,m
        order = sets(s)%geo(j)%nrst-baseline
        counts(order) = counts(order)+1
    end do

    nbase = counts(0)
    labels(0) = 'base'
    if( ubound(labels,1) >= 1 ) labels(1) = 'single'
    if( ubound(labels,1) >= 2 ) labels(2) = 'double'
    if( ubound(labels,1) >= 3 ) labels(3) = 'triple'
    do k=4,ubound(labels,1)
        write(labels(k),'(a,i0)') 'pert_',k
    end do

    goal = m
    do
        w = weights(active(:m))
        total = sum(w)
        if( total <= 0 ) call fail('Selected points have zero total weight')
        call design_spectrum(active(:m),w,block,fit)
        if( m == size(active) ) then
            call report_base(s,block(1),fit,base_min,base_weight,base_sd)
            if( allocated(base_sd) ) call report_gain('all candidates',base_sd,base_weight,fit%sd,total)
            write(DEV_OUT,'(a,i0)') '# Base restraint count = ',baseline
            write(DEV_OUT,'(a,*(1x,a))') '# SIA '//columns,(trim(labels(k)),k=0,ubound(labels,1))
            write(metrics_unit,'(a,*(1x,a))') '# '//columns,(trim(labels(k)),k=0,ubound(labels,1))
        end if
        r = fit%rank

        if( m == goal ) then
            associate(d => fit%sigma)
                condition = ieee_value(0.0d0,ieee_positive_inf)
                sigma_min = 0
                logdet = -condition
                log_pseudodet = 2*sum(log(d(:r)))
                if( r == n ) then
                    sigma_min = d(n)
                    condition = d(1)/sigma_min
                    logdet = log_pseudodet
                end if
                if( m == size(active) ) initial_min = sigma_min
                retention = ieee_value(0.0d0,ieee_quiet_nan)
                if( initial_min > 0 ) retention = (sigma_min/initial_min)**2
                eta_e = ieee_value(0.0d0,ieee_quiet_nan)
                if( base_min > 0 ) eta_e = (sigma_min/base_min)**2*(real(nbase,DEVDP)/m)
                write(row,'(3(1x,i0),7(1x,es19.10e3))') m,r,count(d(:r) <= SIA_WEAK_RATIO*d(1)), &
                                         d(1),sigma_min,condition,logdet,retention,log_pseudodet,eta_e
                write(DEV_OUT,'(2a,*(1x,i0))') 'SIA',trim(row),counts
                write(metrics_unit,'(a,*(1x,i0))') trim(row),counts
            end associate
            call report_uncertainty(DEV_OUT,fit%sd,total)
            if( len_trim(UncertaintyName) > 0 ) call report_uncertainty(uncertainty_unit,fit%sd,total)
            if( m == FinalSize ) exit
            goal = max(FinalSize,m-BatchSize)
        end if

        select case(Design)
            case('d-optimal')
                call reduce_d_optimal(s,counts,goal,w,total,block(1),fit)
            case('e-optimal')
                call reduce_e_optimal(s,counts,w,total,block(1),fit)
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
    call ffdev_sia_report(selected,'Selected energy ('//trim(EnergyMode)//')',total)
    if( allocated(base_sd) ) call report_gain('selected points',base_sd,base_weight,fit%sd,total)

end subroutine reduce

! ==============================================================================
! subroutine remove_point
! ==============================================================================

subroutine remove_point(s,counts,p)

    implicit none
    integer,intent(in)          :: s,p
    integer,intent(inout)       :: counts(0:)
    ! -------------------------------------------
    integer                     :: order
    ! --------------------------------------------------------------------------

    order = sets(s)%geo(active(p))%nrst-baseline
    counts(order) = counts(order)-1
    active(p) = active(m)
    m = m-1

end subroutine remove_point

! ==============================================================================
! subroutine reduce_d_optimal
! ==============================================================================

subroutine reduce_d_optimal(s,counts,goal,w,total,block,fit)

    implicit none
    integer,intent(in)              :: s,goal
    integer,intent(inout)           :: counts(0:)
    real(DEVDP),intent(inout)       :: w(:),total
    type(SIA_BLOCK),intent(in)      :: block
    type(SIA_SPECTRUM),intent(in)   :: fit
    ! -------------------------------------------
    integer                         :: r,k,j,p
    real(DEVDP)                     :: h,t,removed,shift
    real(DEVDP),allocatable         :: factor(:),u(:,:),score(:),v(:)
    logical                         :: centered
    logical,allocatable             :: free(:)
    ! --------------------------------------------------------------------------

    r = fit%rank
    centered = EnergyMode == 'centered'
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
            where( w(:m) < total ) factor(:m) = total/(total-w(:m))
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

        removed = w(p)
        v = u(p,:)*sqrt(factor(p))
        score(p) = score(m)
        w(p) = w(m)
        free(p) = free(m)
        u(p,:) = u(m,:)
        call remove_point(s,counts,p)
        if( m == goal .or. h >= 1-sqrt(epsilon(h)) ) exit

        ! Shift to the new weighted mean before applying (I - v v^T)^(-1/2).
        if( centered ) then
            if( removed >= total ) exit
            shift = sqrt(removed/total)/sqrt(total-removed)
            total = total-removed
        end if
        t = sqrt(1-max(h,0.0d0))
        do j=1,m
            if( centered ) u(j,:) = u(j,:)+v*(sqrt(w(j))*shift)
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
! ==============================================================================

subroutine reduce_e_optimal(s,counts,w,total,block,fit)

    implicit none
    integer,intent(in)              :: s
    integer,intent(inout)           :: counts(0:)
    real(DEVDP),intent(in)          :: w(:),total
    type(SIA_BLOCK),intent(in)      :: block
    type(SIA_SPECTRUM),intent(in)   :: fit
    ! -------------------------------------------
    integer                         :: r,j,p,best_rank,trial_rank
    real(DEVDP),allocatable         :: ratio(:),loss(:),projection(:)
    real(DEVDP)                     :: lo,hi,mid,h,weak,best,volume,best_volume,tol
    real(DEVDP)                     :: cutoff,logdet
    type(SIA_BLOCK)                 :: trial(1)
    type(SIA_SPECTRUM)              :: spectrum
    ! --------------------------------------------------------------------------

    ! Rebuild the SVD after each deletion, independently of reporting frequency.
    r = fit%rank
    p = 0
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
        if( EnergyMode == 'centered' ) loss = loss*(total/(total-w(j)))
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
    call remove_point(s,counts,p)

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
! ==============================================================================

subroutine save_points(s)

    implicit none
    integer                     :: s
    ! -------------------------------------------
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
        associate(rec => records(s)%point(j))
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
