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

module ffdev_err_siareg

use ieee_arithmetic, only: ieee_is_finite
use ffdev_errors_dat
use ffdev_parameters_dat, only: params,nparams,REALM_LAST,REALM_DIH_V,REALM_BOND_R0,REALM_ANGLE_A0
use ffdev_parameters, only: ffdev_parameters_get_realmid,ffdev_parameters_get_realm_name,ffdev_parameters_get_realm_scaling
use ffdev_sia_dat, only: SIA_SPECTRUM,SIA_HEADER
use ffdev_sia_analysis, only: ffdev_sia_svd
use ffdev_utils, only: ffdev_utils_exit

implicit none
private
public :: TypeEFTSIAReg, ffdev_err_siareg_begin, ffdev_err_siareg_event, ffdev_err_siareg_modes
public :: SIA_PRIOR, ffdev_err_siareg_fit, ffdev_err_siareg_terms

type SIA_PRIOR
    integer                     :: generation = 0, stage = 0, run = 0, event = 0, rank = 0
    integer                     :: failed_points = 0, total_points = 0
    integer,allocatable         :: ids(:),active(:)
    real(DEVDP),allocatable     :: point(:),ref(:),scale(:)  ! internal parameter units
    real(DEVDP),allocatable     :: active_scale(:)          ! internal units per scaled step
    real(DEVDP),allocatable     :: vt(:,:),sigma(:),ism(:),norms(:),factor(:)
    real(DEVDP)                 :: cutoff = 0.0d0, tol = 0.0d0
    type(SIA_BLOCK),allocatable :: blocks(:)   ! metadata and masks only
end type SIA_PRIOR

type,extends(RegularizationType) :: TypeEFTSIAReg
    character(MAX_PATH)         :: method = 'spectral-floor', source = 'combined', reference = 'zero'
    character(MAX_PATH)         :: context = 'active', update = 'initial', parameter_scale = 'native'
    character(MAX_PATH)         :: threshold_mode = 'relative', selection = 'dih_v'
    real(DEVDP)                 :: threshold = 0.1d0, power = 2.0d0, max_factor = 1000.0d0
    real(DEVDP)                 :: scales(REALM_LAST) = 0.0d0
    logical,allocatable         :: captured(:)
    real(DEVDP),allocatable     :: initial(:)
    type(SIA_PRIOR)             :: frozen,pending
    integer                     :: serial = 0, configuration = 0
    logical                     :: preparing = .false., rejected = .false.
contains
    procedure :: init_errfce => initialize
    procedure :: load_errfce => configure
    procedure :: set_title_errfce => set_title
    procedure :: calc_errfce => evaluate
    procedure :: print_individual_summary_errfce => report
end type TypeEFTSIAReg

integer,save :: configuration_count = 0

contains

! ==============================================================================
! initialize sets common defaults for a newly allocated err_item.
! ==============================================================================
subroutine initialize(err_item)
    class(TypeEFTSIAReg) :: err_item
    ! --------------------------------------------------------------------------
    call err_item%RegularizationType%init_errfce()
    err_item%OnlyFFOpt = .true.
    err_item%Realm = REALM_DIH_V
    configuration_count = configuration_count+1
    err_item%configuration = configuration_count
end subroutine initialize

! ==============================================================================
! set_title labels the raw error column for err_item.
! ==============================================================================
subroutine set_title(err_item)
    class(TypeEFTSIAReg) :: err_item
    ! --------------------------------------------------------------------------
    err_item%Title = 'SIAReg'
end subroutine set_title

! ==============================================================================
! option reads key from control file fin into value and validates whole words
! against the space-separated choices. Missing keys retain their defaults.
! ==============================================================================
subroutine option(fin,key,value,choices)
    use prmfile
    type(PRMFILE_TYPE),intent(inout) :: fin
    character(*),intent(in)          :: key,choices
    character(*),intent(inout)       :: value
    ! --------------------------------------------------------------------------
    if( prmfile_get_string_by_key(fin,key,value) ) then
        if( index(' '//choices//' ',' '//trim(value)//' ') == 0 .or. index(trim(value),' ') /= 0 ) &
            call ffdev_utils_exit(DEV_ERR,1,'Unknown SIAReg '//key//' '//trim(value)//'. Expected '//choices)
    end if
    write(DEV_OUT,'(3a)') 'SIAReg ',key//' = ',trim(value)
end subroutine option

! ==============================================================================
! configure loads err_item from fin. Realm scales use the same conversion
! as parameter listings, including degrees for angles and phases.
! ==============================================================================
subroutine configure(err_item,fin)
    use prmfile
    use ffdev_control_utils
    class(TypeEFTSIAReg) :: err_item
    type(PRMFILE_TYPE)   :: fin
    ! -------------------------------------------
    integer              :: i
    character(MAX_PATH)  :: key
    ! --------------------------------------------------------------------------
    call err_item%RegularizationType%load_errfce(fin)
    associate(r => err_item)
        if( r%ErrorMode /= EM_WEIS .or. r%SIA .or. r%PrintSIAMatrix ) &
            call ffdev_utils_exit(DEV_ERR,1,'SIAReg requires mode weis. Enable sia on physical sources only.')
        call option(fin,'method',r%method,'ism-l1 ism-l2 svd-l2 spectral-floor')
        call option(fin,'source',r%source,'combined '//SIA_SOURCES)
        call option(fin,'reference',r%reference,'zero initial')
        call option(fin,'update',r%update,'initial summary')
        call option(fin,'context',r%context,'active selected')
        call option(fin,'parameter_scale',r%parameter_scale,'native realm')
        call option(fin,'threshold_mode',r%threshold_mode,'relative absolute')
        if( prmfile_get_string_by_key(fin,'realm',r%selection) ) then
            if( r%selection == 'all' ) then
                r%Realm = 0
            else
                r%Realm = ffdev_parameters_get_realmid(r%selection)
            end if
        end if
        write(DEV_OUT,'(2a)') 'SIAReg realm = ',trim(r%selection)

        ! Reject invalid inputs even for method-specific options.
        call ffdev_ctrl_read_real8(fin,'Threshold (threshold)',r%threshold,'ES21.10')
        call ffdev_ctrl_read_real8(fin,'Power (power)',r%power,'ES21.10')
        call ffdev_ctrl_read_real8(fin,'Maximum factor (max_factor)',r%max_factor,'ES21.10')
        if( .not. all(ieee_is_finite([r%threshold,r%power,r%max_factor,r%Weight,r%ScaleFac])) ) &
            call ffdev_utils_exit(DEV_ERR,1,'SIAReg requires finite settings.')
        if( r%threshold <= 0 .or. (r%threshold_mode == 'relative' .and. r%threshold > 1) ) &
            call ffdev_utils_exit(DEV_ERR,1,'SIAReg threshold must be positive and at most one in relative mode.')
        if( r%power <= 0 .or. r%max_factor < 1 ) &
            call ffdev_utils_exit(DEV_ERR,1,'SIAReg requires power > 0 and max_factor >= 1.')
        if( r%method == 'spectral-floor' .and. r%threshold > sqrt(huge(1.0d0)) ) &
            call ffdev_utils_exit(DEV_ERR,1,'SIAReg threshold squared exceeds numerical range.')

        do i=1,REALM_LAST
            key = 'scale_'//trim(ffdev_parameters_get_realm_name(i))
            if( .not. prmfile_get_real8_by_key(fin,trim(key),r%scales(i)) ) cycle
            if( r%parameter_scale /= 'realm' .or. .not. ieee_is_finite(r%scales(i)) ) &
                call ffdev_utils_exit(DEV_ERR,1,'Expected parameter_scale realm and finite '//trim(key))
            r%scales(i) = r%scales(i)/ffdev_parameters_get_realm_scaling(i)
            if( r%scales(i) <= 0 ) call ffdev_utils_exit(DEV_ERR,1,'Expected positive '//trim(key))
        end do
    end associate
end subroutine configure

! ==============================================================================
! project removes the numerical column span of nuisance from selected in place.
! DGESVD overwrites nuisance with thin left vectors. rel is the rank cutoff.
! ==============================================================================
subroutine project(selected,nuisance,rel)
    real(DEVDP),intent(inout) :: selected(:,:),nuisance(:,:)
    real(DEVDP),intent(in)    :: rel
    ! -------------------------------------------
    real(DEVDP),allocatable   :: work(:),sigma(:)
    real(DEVDP)               :: query(1),dummy(1,1),original
    integer                   :: m,n,k,i,info
    ! --------------------------------------------------------------------------
    m = size(nuisance,1)
    n = size(nuisance,2)
    if( n == 0 ) return
    allocate(sigma(min(m,n)))
    call dgesvd('O','N',m,n,nuisance,m,sigma,dummy,1,dummy,1,query,-1,info)
    if( info /= 0 ) call ffdev_utils_exit(DEV_ERR,1,'SIAReg projection workspace query failed.')
    allocate(work(ceiling(query(1))))
    call dgesvd('O','N',m,n,nuisance,m,sigma,dummy,1,dummy,1,work,size(work),info)
    if( info /= 0 ) call ffdev_utils_exit(DEV_ERR,1,'SIAReg nuisance SVD failed.')
    k = count(sigma > rel*sigma(1))
    if( k == 0 ) return

    ! Prevent cancellation residue from setting its own relative rank scale.
    associate(q => nuisance(:,:k))
        do i=1,size(selected,2)
            original = norm2(selected(:,i))
            selected(:,i) = selected(:,i)-matmul(q,matmul(transpose(q),selected(:,i)))
            if( norm2(selected(:,i)) <= rel*original ) selected(:,i) = 0.0d0
        end do
    end associate
end subroutine project

! ==============================================================================
! ffdev_err_siareg_fit consumes scaled selected and nuisance matrices b and u.
! Store the complete basis and adaptive factors in state using settings r and
! relative SIA tolerance rel. Both matrices are overwritten.
! ==============================================================================
subroutine ffdev_err_siareg_fit(r,state,b,u,rel)
    class(TypeEFTSIAReg),intent(in) :: r
    type(SIA_PRIOR),intent(inout)   :: state
    real(DEVDP),intent(inout)       :: b(:,:),u(:,:)
    real(DEVDP),intent(in)          :: rel
    ! -------------------------------------------
    integer                         :: i,k,n,info
    real(DEVDP)                     :: support(size(b,2)),gap,limit
    ! --------------------------------------------------------------------------
    n = size(b,2)
    ! Project before computing any selected-column support metrics.
    call project(b,u,rel)
    allocate(state%norms(n),state%ism(n),state%sigma(n),state%vt(n,n),state%factor(n))
    state%norms = norm2(b,dim=1)
    call ffdev_sia_svd(b,state%sigma,state%vt,info)
    if( info /= 0 ) call ffdev_utils_exit(DEV_ERR,1,'SIAReg selected SVD failed.')
    state%tol = rel*state%sigma(1)
    k = count(state%sigma > state%tol)
    state%rank = k
    state%sigma(k+1:) = 0.0d0

    ! Reciprocal standard deviation equals independent sensitivity only if
    ! the coordinate has no component in the complete numerical null space.
    state%ism = 0.0d0
    if( k == 0 ) write(DEV_OUT,'(a)') '# SIAReg selected matrix has rank zero.'
    do i=1,n
        if( k == 0 .or. norm2(state%vt(k+1:,i)) > rel ) cycle
        state%ism(i) = state%sigma(k)/norm2(state%vt(:k,i)*(state%sigma(k)/state%sigma(:k)))
    end do
    ! Select the support measure for the configured threshold.
    support = state%sigma
    if( index(r%method,'ism-') == 1 ) then
        support = state%ism
        if( maxval(support) == 0 ) write(DEV_OUT,'(a)') &
            '# No independent support. Consider spectral-floor for jointly supported combinations.'
    end if
    state%cutoff = r%threshold
    if( r%threshold_mode == 'relative' ) state%cutoff = r%threshold*maxval(support)
    if( r%method == 'spectral-floor' ) then
        if( state%cutoff == 0 ) write(DEV_OUT,'(a)') &
            '# Zero relative floor has no effect. Use an absolute threshold or adaptive L2.'
        state%factor = max(0.0d0,state%cutoff**2-support**2)
        return
    end if

    ! Clamp before exponentiation, even for very large powers.
    limit = log(r%max_factor)
    state%factor = 1.0d0
    do i=1,n
        if( support(i) == 0 ) then
            state%factor(i) = r%max_factor
        else if( support(i) < state%cutoff ) then
            gap = log(state%cutoff)-log(support(i))
            if( gap <= 0 ) cycle
            if( r%power >= limit/gap ) then
                state%factor(i) = r%max_factor
            else
                state%factor(i) = exp(r%power*gap)
            end if
        end if
    end do
end subroutine ffdev_err_siareg_fit

! ==============================================================================
! ffdev_err_siareg_terms returns raw contributions for scaled deviations z
! under method and frozen state. c receives parameter or mode coordinates.
! ==============================================================================
subroutine ffdev_err_siareg_terms(method,state,z,c,terms)
    character(*),intent(in)       :: method
    type(SIA_PRIOR),intent(in)    :: state
    real(DEVDP),intent(in)        :: z(:)
    real(DEVDP),intent(out)       :: c(:),terms(:)
    ! --------------------------------------------------------------------------
    c = z
    if( index(method,'ism-') /= 1 ) c = matmul(state%vt,z)
    if( method == 'ism-l1' ) then
        terms = state%factor*abs(c)
    else
        terms = state%factor*c**2
    end if
    if( method /= 'spectral-floor' ) terms = terms/size(z)
end subroutine ffdev_err_siareg_terms

! ==============================================================================
! evaluate sets err_item's raw value from current independent parameters.
! Only the physical baseline may precede snapshot installation.
! ==============================================================================
subroutine evaluate(err_item)
    class(TypeEFTSIAReg) :: err_item
    ! -------------------------------------------
    real(DEVDP)          :: c(err_item%TermCount),terms(err_item%TermCount)
    ! --------------------------------------------------------------------------
    err_item%RepValue = 0.0d0
    if( .not. err_item%Enabled .or. err_item%preparing ) return
    associate(s => err_item%frozen)
        if( s%generation == 0 ) call ffdev_utils_exit(DEV_ERR,1,'Missing SIAReg stage baseline.')
        if( err_item%TermCount == 0 ) return
        call ffdev_err_siareg_terms(err_item%method,s,(params(s%ids)%value-s%ref)/s%scale,c,terms)
        err_item%RepValue = sum(terms)
    end associate
end subroutine evaluate

! ==============================================================================
! ffdev_err_siareg_begin invalidates all stage-dependent data before evaluating
! the physical baseline. Preserve configuration references by global root ID.
! ==============================================================================
subroutine ffdev_err_siareg_begin()
    integer :: i,j
    ! --------------------------------------------------------------------------
    do i=1,NumOfErrorFces
        select type(r => ErrorFceList(i)%ErrFce)
        type is(TypeEFTSIAReg)
            if( .not. r%Enabled ) cycle
            ! Validate the physical source independently of selection size.
            do j=1,NumOfErrorFces
                associate(item => ErrorFceList(j)%ErrFce)
                    if( .not. item%Enabled .or. .not. item%SIA ) cycle
                    if( index(' '//SIA_SOURCES//' ',' '//trim(item%Section)//' ') == 0 ) cycle
                    if( r%source == 'combined' .or. item%Section == r%source ) exit
                end associate
            end do
            if( j > NumOfErrorFces ) call ffdev_utils_exit(DEV_ERR,1,'SIAReg unavailable: '//trim(r%source)// &
                '. Set enabled on and sia on for the requested physical source.')
            r%preparing = .true.
            r%rejected = .false.
            r%pending = SIA_PRIOR()
            r%TermCount = 0
            if( .not. allocated(r%initial) ) then
                allocate(r%initial(nparams),r%captured(nparams))
                r%captured = .false.
                r%initial = 0.0d0
            end if
            if( size(r%initial) /= nparams ) call ffdev_utils_exit(DEV_ERR,1, &
                'Global parameter table changed. Supply a new [siareg] configuration.')
        end select
    end do
end subroutine ffdev_err_siareg_begin

! ==============================================================================
! changed compares source identities and all observation indices in old and new.
! ==============================================================================
logical function changed(old,new)
    type(SIA_PRIOR),intent(in) :: old,new
    ! -------------------------------------------
    integer                    :: i
    ! --------------------------------------------------------------------------
    changed = .false.
    if( .not. allocated(old%blocks) ) return
    changed = .true.
    if( size(old%blocks) /= size(new%blocks) ) return
    if( old%failed_points /= new%failed_points ) return
    do i=1,size(old%blocks)
        associate(a => old%blocks(i),b => new%blocks(i))
            if( a%source /= b%source .or. a%nobs /= b%nobs ) return
            if( any(a%mask /= b%mask) ) return
        end associate
    end do
    changed = .false.
end function changed

! ==============================================================================
! build prepares state for configuration r at summary event logmode from the
! normalized physical blocks. failed lists unavailable sources. Success ok
! distinguishes a valid empty selection or rank-zero fit from missing data.
! ==============================================================================
subroutine build(r,blocks,failed,logmode,state,ok)
    use ffdev_targetset_dat, only: sets,nsets
    class(TypeEFTSIAReg),intent(inout) :: r
    type(SIA_BLOCK),intent(in)         :: blocks(:)
    character(*),intent(in)            :: failed(:)
    integer,intent(in)                 :: logmode
    type(SIA_PRIOR),intent(out)        :: state
    logical,intent(out)                :: ok
    ! -------------------------------------------
    logical                            :: roots(nparams),selected(nparams),include(size(blocks))
    integer,allocatable                :: cols(:),others(:),indices(:)
    integer                            :: i,j,m,n,k,last,obs,realm
    real(DEVDP),allocatable            :: b(:,:),u(:,:),d(:)
    real(DEVDP)                        :: rel
    ! --------------------------------------------------------------------------
    ok = .false.
    roots = params(:nparams)%identity == 0
    selected = roots .and. (r%Realm == 0 .or. params(:nparams)%realm == r%Realm)
    roots = roots .and. params(:nparams)%enabled
    if( .not. r%OnlyFFOpt .and. any(selected .and. .not. roots) ) &
        call ffdev_utils_exit(DEV_ERR,1,'SIA has no inactive columns for onlyffopt off. Activate the realm or use onlyffopt on.')
    selected = selected .and. roots
    state%active = pack([(i,i=1,nparams)],roots)
    state%ids = pack([(i,i=1,nparams)],selected)
    state%point = params(state%active)%value
    state%stage = CurrentProgID
    state%run = CurrentProgRP
    state%event = logmode
    state%generation = r%serial+1
    n = size(state%ids)
    include = r%source == 'combined' .or. blocks%source == r%source
    if( n == 0 ) then
        write(DEV_OUT,'(a)') '# SIAReg empty selection, zero penalty.'
        ok = .true.
        return
    end if
    if( .not. any(include) ) return
    if( any(failed == r%source) .or. (r%source == 'combined' .and. any(failed /= '')) ) return

    ! Map each compact block through the same independent root ordering.
    indices = [(i,i=1,size(state%active))]
    cols = pack(indices,selected(state%active))
    others = pack(indices,.not. selected(state%active) .and. r%context == 'active')
    allocate(d(size(indices)))
    d = 1.0d0
    do i=1,size(indices)
        j = state%active(i)
        if( r%context == 'selected' .and. .not. selected(j) ) cycle
        realm = params(j)%realm
        if( r%parameter_scale == 'realm' ) then
            d(i) = r%scales(realm)
            if( d(i) <= 0 ) call ffdev_utils_exit(DEV_ERR,1,'Missing SIAReg scale_'//trim(ffdev_parameters_get_realm_name(realm)))
        end if
        if( .not. selected(j) ) cycle
        if( .not. r%captured(j) .and. r%reference == 'initial' ) r%initial(j) = params(j)%value
        r%captured(j) = .true.
    end do
    state%active_scale = d
    state%scale = d(cols)
    do i=1,nsets
        state%total_points = state%total_points+sets(i)%ngeos
        state%failed_points = state%failed_points+count(sets(i)%geo(:sets(i)%ngeos)%trg_crd_optfailed)
    end do
    state%ref = r%initial(state%ids)
    if( r%parameter_scale == 'native' .and. any(params(state%active([cols,others]))%realm /= params(state%ids(1))%realm) ) &
        write(DEV_OUT,'(a)') '# Warning: mixed native units can dominate SIAReg conditioning. Consider realm scaling.'
    if( r%reference == 'zero' .and. any(params(state%ids)%realm == REALM_BOND_R0 .or. &
        params(state%ids)%realm == REALM_ANGLE_A0) ) write(DEV_OUT,'(a)') '# Warning: zero equilibrium reference.'

    ! Reuse compact normalized rows, retaining masks but releasing matrices after fitting.
    m = 0
    obs = 0
    allocate(state%blocks(count(include)))
    k = 0
    do i=1,size(blocks)
        if( .not. include(i) ) cycle
        k = k+1
        associate(a => blocks(i),meta => state%blocks(k))
            if( size(a%ids) /= size(indices) ) return
            if( any(a%ids /= state%active) .or. .not. all(ieee_is_finite(a%rows)) ) return
            if( .not. ieee_is_finite(a%weight) ) return
            m = m+size(a%rows,1)
            obs = obs+a%nobs
            meta%name = a%name
            meta%source = a%source
            meta%weight = a%weight
            meta%nobs = a%nobs
            meta%mask = a%mask
            meta%relaxed = a%relaxed
            meta%numerical = a%numerical
            meta%labels = a%labels(cols)
        end associate
    end do
    if( changed(r%frozen,state) ) write(DEV_OUT,'(a)') '# SIAReg physical blocks or observation masks changed from baseline.'
    ! Stack in scaled coordinates without normalizing individual columns.
    allocate(b(m,n),u(m,size(others)))
    k = 0
    do i=1,size(blocks)
        if( .not. include(i) ) cycle
        associate(a => blocks(i))
            last = k+size(a%rows,1)
            b(k+1:last,:) = sqrt(a%weight)*a%rows(:,cols)
            u(k+1:last,:) = sqrt(a%weight)*a%rows(:,others)
            k = last
        end associate
    end do
    do i=1,n
        b(:,i) = b(:,i)*d(cols(i))
    end do
    do i=1,size(others)
        u(:,i) = u(:,i)*d(others(i))
    end do
    rel = epsilon(1.0d0)*max(obs,n+size(others))
    if( any(state%blocks%numerical) ) rel = max(rel,sqrt(epsilon(1.0d0)))
    call ffdev_err_siareg_fit(r,state,b,u,rel)
    ok = .true.
end subroutine build

! ==============================================================================
! ffdev_err_siareg_event consumes physical blocks and failures at logmode.
! Only a serial stage baseline installs a prior and adds it to total. Later
! summaries may replace a diagnostic candidate but never the accepted objective.
! ==============================================================================
subroutine ffdev_err_siareg_event(blocks,failed,logmode,total)
    type(SIA_BLOCK),intent(in) :: blocks(:)
    character(*),intent(in)    :: failed(:)
    integer,intent(in)         :: logmode
    real(DEVDP),intent(inout)  :: total
    ! -------------------------------------------
    type(SIA_PRIOR)            :: candidate
    logical                    :: ok
    integer                    :: i
    ! --------------------------------------------------------------------------
    do i=1,NumOfErrorFces
        select type(r => ErrorFceList(i)%ErrFce)
        type is(TypeEFTSIAReg)
            if( .not. r%Enabled ) cycle
            if( .not. r%preparing .and. r%update == 'initial' ) cycle
            call build(r,blocks,failed,logmode,candidate,ok)
            r%rejected = .not. ok
            if( .not. ok ) then
                if( r%preparing ) call ffdev_utils_exit(DEV_ERR,1,'SIAReg unavailable: '//trim(r%source)// &
                    '. Enable physical penalty and sia, check valid observations, column IDs and nonzero weis RMS.')
                write(DEV_OUT,'(a)') '# SIAReg candidate rejected: incomplete data. Keeping stage baseline.'
                cycle
            end if
            r%serial = candidate%generation
            if( r%preparing ) then
                r%frozen = candidate
                r%TermCount = size(candidate%ids)
                r%preparing = .false.
                call r%calc_errfce()
                total = total+r%Weight*r%RepValue/r%ScaleFac
                write(DEV_OUT,'(a,i0)') '# SIAReg installed common stage baseline generation ',r%serial
            else
                r%pending = candidate
                write(DEV_OUT,'(a,i0,a,i0)') '# SIAReg pending generation ',r%serial, &
                    ' deferred through solver and trial comparisons. Active generation ',r%frozen%generation
                if( r%PrintSummary ) call details(r,candidate)
            end if
        end select
    end do
end subroutine ffdev_err_siareg_event

! ==============================================================================
! report prints the installed err_item generation and its objective contribution.
! ==============================================================================
subroutine report(err_item)
    class(TypeEFTSIAReg) :: err_item
    ! --------------------------------------------------------------------------
    if( .not. err_item%Enabled ) return
    associate(r => err_item)
        write(DEV_OUT,'(a,3i8)') '# SIAReg enabled configuration, active generation, pending generation ', &
            r%configuration,r%frozen%generation,r%pending%generation
        if( r%rejected ) write(DEV_OUT,'(a)') '# Latest SIAReg candidate rejected. Active generation unchanged.'
        write(DEV_OUT,'(a,2es24.15)') '# SIAReg raw weighted ',r%RepValue,r%RepValue*r%Weight/r%ScaleFac
        if( r%PrintSummary ) call details(r,r%frozen)
    end associate
end subroutine report

! ==============================================================================
! details reports configuration r and state s in scaled coordinates at the
! current point. Display angular values and characteristic scales in degrees.
! ==============================================================================
subroutine details(r,s)
    class(TypeEFTSIAReg),intent(in) :: r
    type(SIA_PRIOR),intent(in)      :: s
    ! -------------------------------------------
    integer                         :: i,j,n,id,points
    real(DEVDP)                     :: g,inc,ratio,unit,vif
    real(DEVDP),allocatable         :: c(:),terms(:)
    ! --------------------------------------------------------------------------
    n = size(s%ids)
    write(DEV_OUT,'(a,7(1x,a))') '# SIAReg method source realm context reference scale update',trim(r%method), &
        trim(r%source),trim(r%selection),trim(r%context),trim(r%reference),trim(r%parameter_scale),trim(r%update)
    write(DEV_OUT,'(a,4i8)') '# Generation stage run event ',s%generation,s%stage,s%run,s%event
    write(DEV_OUT,'(a,3i8)') '# Active selected nuisance (physical only, no nuisance priors) ', &
        size(s%active),n,merge(size(s%active)-n,0,r%context == 'active')
    if( n == 0 ) return
    write(DEV_OUT,'(a,2i8)') '# Snapshot total points and failed geometry optimizations ',s%total_points,s%failed_points
    if( r%context == 'active' .and. size(s%active) > n ) then
        write(DEV_OUT,'(a)') '# Nuisance ID, realm and scale (angles in degrees)'
        do i=1,size(s%active)
            id = s%active(i)
            if( any(s%ids == id) ) cycle
            unit = ffdev_parameters_get_realm_scaling(params(id)%realm)
            write(DEV_OUT,'(i8,1x,a12,es18.9)') id,trim(ffdev_parameters_get_realm_name(params(id)%realm)),unit*s%active_scale(i)
        end do
    end if
    do i=1,size(s%blocks)
        associate(a => s%blocks(i))
            points = 1
            do j=2,a%nobs
                if( any(a%mask(:2,j) /= a%mask(:2,j-1)) ) points = points+1
            end do
            write(DEV_OUT,'(3a,3i8,es18.9)') '# Block ',trim(a%name),' observations, points, excluded (incl. refs), a ', &
                a%nobs,points,s%total_points-points,a%weight
            if( a%relaxed ) then
                write(DEV_OUT,'(a)') '# Restrained geometry response, solvent derivatives omitted.'
            else
                write(DEV_OUT,'(a)') '# Fixed coordinates, solvent derivatives omitted.'
            end if
        end associate
    end do
    write(DEV_OUT,'(a)') '# Frozen information a = w/s^2 (we2is2), w/(2s RMS) (weis).'
    write(DEV_OUT,'(3a,4es17.8)') '# Threshold ',trim(r%threshold_mode),' configured effective weight scale_fac ', &
        r%threshold,s%cutoff,r%Weight,r%ScaleFac
    if( r%method /= 'spectral-floor' ) write(DEV_OUT,'(a,2es17.8)') '# Power cap ',r%power,r%max_factor
    write(DEV_OUT,'(a,i8,es17.8)') '# Projected data rank and tolerance ',s%rank,s%tol
    if( s%rank == n ) then
        write(DEV_OUT,'(a,es17.8)') '# Condition number ',s%sigma(1)/s%sigma(n)
    else
        write(DEV_OUT,'(a)') '# Condition number unbounded.'
    end if

    ! Use the objective evaluator for row contributions, including its normalization.
    allocate(c(n),terms(n))
    call ffdev_err_siareg_terms(r%method,s,(params(s%ids)%value-s%ref)/s%scale,c,terms)
    write(DEV_OUT,'(a)') '# Scaled independent roots. Values in kcal/mol, Angstrom, degrees or internal derived units.'
    write(DEV_OUT,'(2a)') SIA_HEADER,' Reference Current Scale L2Norm VIF(-1 unbounded) ISM [Alpha RawContribution]'
    do i=1,n
        id = s%ids(i)
        unit = ffdev_parameters_get_realm_scaling(params(id)%realm)
        vif = -1.0d0
        if( s%ism(i) > 0 ) vif = (s%norms(i)/s%ism(i))**2
        write(DEV_OUT,'(a,6es18.9)',advance='no') s%blocks(1)%labels(i), &
            unit*s%ref(i),unit*params(id)%value,unit*s%scale(i),s%norms(i),vif,s%ism(i)
        if( index(r%method,'ism-') == 1 ) write(DEV_OUT,'(2es18.9)',advance='no') s%factor(i),terms(i)
        write(DEV_OUT,*)
    end do
    if( index(r%method,'ism-') == 1 ) return

    g = r%Weight/r%ScaleFac
    if( r%method == 'svd-l2' ) g = g/n
    write(DEV_OUT,'(a)') '# Mode Sigma RelSigma DataSigma2 Alpha/Lambda EffectiveIncrement EffectiveSigma2 c RawContribution'
    do i=1,n
        inc = g*s%factor(i)
        ratio = 0.0d0
        if( s%sigma(1) > 0 ) ratio = s%sigma(i)/s%sigma(1)
        write(DEV_OUT,'(i6,8es18.9)') i,s%sigma(i),ratio,s%sigma(i)**2,s%factor(i),inc,s%sigma(i)**2+inc,c(i),terms(i)
        if( s%sigma(i) <= s%cutoff .or. ratio <= 1.0d-3 ) &
            write(DEV_OUT,'(a,*(i8,es16.7))') '# Scaled direction ID/component ',(s%ids(j),s%vt(i,j),j=1,n)
    end do
end subroutine details

! ==============================================================================
! ffdev_err_siareg_modes reports symmetric local changes along native physical
! fit directions ordered by global ids. Linear cusps are separate from curvature.
! ==============================================================================
subroutine ffdev_err_siareg_modes(ids,fit)
    integer,intent(in)             :: ids(:)
    type(SIA_SPECTRUM),intent(in)  :: fit
    ! -------------------------------------------
    integer                        :: i,j,k,column(nparams)
    real(DEVDP)                    :: kink,quad,g
    real(DEVDP),allocatable        :: step(:)
    ! --------------------------------------------------------------------------
    column = 0
    column(ids) = [(i,i=1,size(ids))]
    do k=1,NumOfErrorFces
        select type(r => ErrorFceList(k)%ErrFce)
        type is(TypeEFTSIAReg)
            if( .not. r%Enabled .or. r%TermCount == 0 ) cycle
            associate(s => r%frozen)
                g = r%Weight/r%ScaleFac
                if( r%method /= 'spectral-floor' ) g = g/r%TermCount
                if( any(column(s%ids) == 0) ) call ffdev_utils_exit(DEV_ERR,1,'Inconsistent combined SIA column mapping.')
                allocate(step(r%TermCount))
                write(DEV_OUT,'(a)') '# Separate regularization effect along combined data modes: SIAReg'
                write(DEV_OUT,'(a)') '# Mode Data sigma^2 Reg |step| Reg step^2 (symmetric local change)'
                do j=1,size(ids)
                    step = fit%vt(j,column(s%ids))/s%scale
                    kink = 0.0d0
                    quad = 0.0d0
                    if( r%method == 'ism-l1' ) then
                        kink = g*sum(s%factor*abs(step),mask=params(s%ids)%value == s%ref)
                    else
                        if( r%method /= 'ism-l2' ) step = matmul(s%vt,step)
                        quad = g*sum(s%factor*step**2)
                    end if
                    write(DEV_OUT,'(i6,3es17.7)') j,fit%sigma(j)**2,kink,quad
                end do
                deallocate(step)
            end associate
        end select
    end do
end subroutine ffdev_err_siareg_modes

end module ffdev_err_siareg
