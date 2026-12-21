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

! Independent of penalty and optimizer modules so other programs can compare
! candidate observations using the same stacked-Jacobian calculations.
module ffdev_sia_analysis

use ffdev_sia_dat, only: SIA_BLOCK, SIA_SPECTRUM, SIA_GAIN, SIA_WEAK_RATIO, SIA_HEADER, SIA_RULE
use ffdev_constants
use ffdev_variables, only: DEV_OUT

implicit none
private
public :: ffdev_sia_svd, ffdev_sia_spectrum, ffdev_sia_gain, ffdev_sia_leave_one_out
public :: ffdev_sia_compare, ffdev_sia_diagnostics

contains

! ==============================================================================
! subroutine ffdev_sia_svd
! Compute singular values and all right singular vectors, including null modes.
! DGESVD overwrites jac. The first call queries the required workspace.
! ==============================================================================

subroutine ffdev_sia_svd(jac,sigma,vt,info)

    real(DEVDP),intent(inout)   :: jac(:,:)
    real(DEVDP),intent(out)     :: sigma(:),vt(:,:)
    integer,intent(out)         :: info
    ! --------------------------------------------
    real(DEVDP),allocatable     :: work(:)
    real(DEVDP)                 :: dummy(1,1),query(1)
    integer                     :: m,n,lwork
    external                    :: dgesvd
    ! --------------------------------------------------------------------------

    m = size(jac,1)
    n = size(jac,2)
    sigma = 0.0d0
    call dgesvd('N','A',m,n,jac,m,sigma,dummy,1,vt,n,query,-1,info)
    if( info /= 0 ) return
    lwork = max(1,ceiling(query(1)))
    allocate(work(lwork))
    call dgesvd('N','A',m,n,jac,m,sigma,dummy,1,vt,n,work,lwork,info)

end subroutine ffdev_sia_svd

! ==============================================================================
! subroutine ffdev_sia_spectrum
! Stack the weighted blocks and estimate parameter uncertainties.
! Use the full fit's absolute cutoff for every omission. Recomputing a
! relative cutoff after removing a large penalty can spuriously increase rank.
! ==============================================================================

subroutine ffdev_sia_spectrum(blocks,fit,info,omit,tolerance)

    type(SIA_BLOCK),intent(in)      :: blocks(:)
    type(SIA_SPECTRUM),intent(out)  :: fit
    integer,intent(out)             :: info
    integer,optional,intent(in)     :: omit
    real(DEVDP),optional,intent(in) :: tolerance
    ! --------------------------------------------
    real(DEVDP),allocatable         :: jac(:,:)
    real(DEVDP)                     :: rel
    integer                         :: i,j,m,n,k,last,skip,obs
    ! --------------------------------------------------------------------------

    info = -1
    skip = 0
    if( present(omit) ) skip = omit
    if( size(blocks) == 0 ) return
    if( .not. allocated(blocks(1)%rows) ) return
    n = size(blocks(1)%rows,2)
    m = 0
    obs = 0
    do i=1,size(blocks)
        if( i == skip ) cycle
        if( .not. allocated(blocks(i)%rows) ) return
        if( size(blocks(i)%rows,2) /= n .or. blocks(i)%weight < 0.0d0 ) return
        m = m+size(blocks(i)%rows,1)
        obs = obs+max(blocks(i)%nobs,size(blocks(i)%rows,1))
    end do
    if( m == 0 .or. n == 0 ) return

    ! Scale each block by the square root of its objective weight.
    allocate(jac(m,n),fit%sigma(n),fit%vt(n,n),fit%sd(n))
    k = 0
    do i=1,size(blocks)
        if( i == skip ) cycle
        last = k+size(blocks(i)%rows,1)
        jac(k+1:last,:) = sqrt(blocks(i)%weight)*blocks(i)%rows
        k = last
    end do
    call ffdev_sia_svd(jac,fit%sigma,fit%vt,info)
    if( info /= 0 ) return

    ! Use the original observation count even when the blocks are compact.
    rel = epsilon(1.0d0)*max(obs,n)
    if( any(blocks%numerical) ) rel = max(rel,sqrt(epsilon(1.0d0)))
    fit%tol = rel*fit%sigma(1)
    if( present(tolerance) ) fit%tol = tolerance
    fit%rank = count(fit%sigma > fit%tol)
    k = fit%rank

    ! Leave the uncertainty unbounded for parameters with a null component.
    fit%sd = -1.0d0
    do j=1,n
        if( norm2(fit%vt(k+1:n,j)) > rel ) cycle
        fit%sd(j) = norm2(fit%vt(:k,j)/fit%sigma(:k))
    end do

end subroutine ffdev_sia_spectrum

! ==============================================================================
! subroutine ffdev_sia_gain
! Compare a baseline with the same observations plus a candidate block.
! ==============================================================================

subroutine ffdev_sia_gain(base,full,rows,gain)

    type(SIA_SPECTRUM),intent(in)    :: base,full
    real(DEVDP),intent(in)          :: rows(:,:)
    type(SIA_GAIN),intent(out)      :: gain
    real(DEVDP)                     :: length,threshold
    ! --------------------------------------------
    integer                         :: n,j
    ! --------------------------------------------------------------------------

    n = size(full%sigma)
    gain%base_rank = base%rank
    gain%rank_gain = full%rank-base%rank
    gain%base_condition = -1.0d0
    if( base%rank == n ) gain%base_condition = base%sigma(1)/base%sigma(n)

    ! E-optimality uses lambda_min(J^T J). Numerically null modes count as zero.
    gain%emin_gain = 0.0d0
    if( full%rank == n ) gain%emin_gain = full%sigma(n)**2
    if( base%rank == n ) gain%emin_gain = max(0.0d0,gain%emin_gain-base%sigma(n)**2)
    gain%logdet = -1.0d0
    gain%weakest = -1.0d0
    if( base%rank == n .and. full%rank == n ) then
        gain%logdet = max(0.0d0,2*sum(log(full%sigma)-log(base%sigma)))
        gain%weakest = max(1.0d0,full%sigma(n)/base%sigma(n))
    end if

    ! Project the candidate rows onto weak and null modes of the baseline.
    gain%complement = -1.0d0
    gain%redundancy = -1.0d0
    length = norm2(rows)
    if( length > 0.0d0 ) then
        threshold = max(base%tol,SIA_WEAK_RATIO*base%sigma(1))
        gain%complement = 0.0d0
        do j=1,n
            if( base%sigma(j) > threshold ) cycle
            gain%complement = gain%complement+(norm2(matmul(rows,base%vt(j,:)))/length)**2
        end do
        gain%complement = min(1.0d0,gain%complement)
        gain%redundancy = 1.0d0-gain%complement
    end if

    ! A reduction of -2 marks a parameter that becomes identifiable.
    allocate(gain%reduction(n))
    gain%reduction = -1.0d0
    do j=1,n
        if( full%sd(j) < 0.0d0 ) cycle
        if( base%sd(j) < 0.0d0 ) then
            gain%reduction(j) = -2.0d0
        else if( base%sd(j) > 0.0d0 ) then
            gain%reduction(j) = 100*max(0.0d0,1-full%sd(j)/base%sd(j))
        end if
    end do

end subroutine ffdev_sia_gain

! ==============================================================================
! subroutine ffdev_sia_leave_one_out
! Compute all incremental metrics without writing a report. A block can
! represent one penalty, one geometry or any group of observations.
! ==============================================================================

subroutine ffdev_sia_leave_one_out(blocks,full,gain,info)

    type(SIA_BLOCK),intent(in)              :: blocks(:)
    type(SIA_SPECTRUM),intent(out)          :: full
    type(SIA_GAIN),allocatable,intent(out)  :: gain(:)
    integer,intent(out)                     :: info
    ! --------------------------------------------
    type(SIA_SPECTRUM)                      :: base
    integer                                 :: i
    ! --------------------------------------------------------------------------

    info = -1
    if( size(blocks) < 2 ) return
    do i=1,size(blocks)
        if( .not. allocated(blocks(i)%rows) ) return
        if( size(blocks(i)%rows,1) == 0 ) return
        if( allocated(blocks(i)%ids) .neqv. allocated(blocks(1)%ids) ) return
        if( allocated(blocks(i)%ids) ) then
            if( size(blocks(i)%ids) /= size(blocks(i)%rows,2) ) return
            if( size(blocks(i)%ids) /= size(blocks(1)%ids) ) return
            if( any(blocks(i)%ids /= blocks(1)%ids) ) return
        end if
    end do

    ! Fix the rank cutoff before removing each block in turn.
    call ffdev_sia_spectrum(blocks,full,info)
    if( info /= 0 ) return
    allocate(gain(size(blocks)))
    do i=1,size(blocks)
        call ffdev_sia_spectrum(blocks,base,info,i,full%tol)
        if( info /= 0 ) return
        call ffdev_sia_gain(base,full,blocks(i)%rows,gain(i))
        if( blocks(i)%weight == 0.0d0 ) then
            gain(i)%complement = -1.0d0
            gain(i)%redundancy = -1.0d0
        end if
    end do

end subroutine ffdev_sia_leave_one_out

! ==============================================================================
! subroutine ffdev_sia_compare
! Report the combined fit and the contribution of each penalty. Return the
! full spectrum when requested for the regularization analysis.
! ==============================================================================

subroutine ffdev_sia_compare(blocks,result)

    type(SIA_BLOCK),intent(in)              :: blocks(:)
    type(SIA_SPECTRUM),optional,intent(out) :: result
    ! --------------------------------------------
    type(SIA_SPECTRUM)                      :: full,single
    type(SIA_GAIN),allocatable              :: gain(:)
    integer                                 :: i,j,n,info
    character(14)                           :: d,r,c,names(size(blocks))
    character(len(SIA_HEADER))              :: parameter
    character(48)                           :: combination
    integer                                 :: pos
    ! --------------------------------------------------------------------------

    if( size(blocks) < 2 ) return
    write(DEV_OUT,'(/,a)') '# Combined sensitivity and identifiability analysis (SIA)'
    write(DEV_OUT,'(a)') '# Enabled physical penalties with SIA on. Regularization excluded.'
    write(DEV_OUT,'(a)') '# Local information weights: we2is2 = w/s^2, weis = w/(2*s*RMSE) (quadratic approximation).'
    write(DEV_OUT,'(a)') '# Block  Observations  Information weight  Penalty'
    do i=1,size(blocks)
        if( .not. allocated(blocks(i)%ids) ) goto 800
        write(DEV_OUT,'(i7,i14,es20.8,2x,a)') i,blocks(i)%nobs,blocks(i)%weight,trim(blocks(i)%name)
    end do
    call ffdev_sia_leave_one_out(blocks,full,gain,info)
    if( info == -1 ) goto 800
    if( info /= 0 ) goto 900
    n = size(full%sigma)
    write(DEV_OUT,'(a,i0,a,i0,a,es14.6)') '# Combined rank = ',full%rank,' of ',n,', common tolerance = ',full%tol
    write(DEV_OUT,'(a,a)') '# Combined condition number = ',trim(condition(full))
    write(DEV_OUT,'(a,*(1x,es14.6))') '# Combined singular values',full%sigma

    ! Use the combined cutoff even for single penalties, so ranks are comparable.
    do i=1,size(blocks)
        pos = index(trim(blocks(i)%name)//' ',' ')
        names(i) = blocks(i)%name(:pos-1)
        if( pos == 1 .or. any(names(:i-1) == names(i)) ) write(names(i),'("Block ",i0)') i
    end do
    write(DEV_OUT,'(/,a,i0)') '# Independent optimized parameters = ',n
    write(DEV_OUT,'(a)') '# Penalties                                       Rank      Identifiable combinations'
    do i=1,size(blocks)
        if( size(blocks) == 2 ) then
            call rank_line(names(i),gain(3-i)%base_rank)
        else
            call ffdev_sia_spectrum(blocks(i:i),single,info,tolerance=full%tol)
            if( info /= 0 ) goto 900
            call rank_line(names(i),single%rank)
        end if
    end do

    ! With two penalties the individual ranks already cover both omissions.
    if( size(blocks) > 2 ) then
        do i=size(blocks),1,-1
            if( size(blocks) == 3 ) then
                combination = ''
                do j=1,size(blocks)
                    if( j == i ) cycle
                    if( len_trim(combination) > 0 ) combination = trim(combination)//' +'
                    combination = adjustl(trim(combination)//' '//names(j))
                end do
            else
                combination = 'All except '//trim(names(i))
            end if
            call rank_line(combination,gain(i)%base_rank)
        end do
    end if
    call rank_line('All combined',full%rank)

    write(DEV_OUT,'(/,a)') '# Contribution of each penalty when added to all the others'
    write(DEV_OUT,'(a)') '# Rank and condition number describe the fit without that penalty.'
    write(DEV_OUT,'(a)') '# D-optimality = change in log determinant of J^T J. E-optimality = change in its minimum eigenvalue.'
    write(DEV_OUT,'(a)') '# Weakest gain = percentage increase in the smallest singular value.'
    write(DEV_OUT,'(a)') '# Complementarity = sensitivity in weak modes (sigma ratio <= 1e-3). Redundancy = remaining share.'
    write(DEV_OUT,'(2a)') '# Penalty        Rank  Rank gain      Condition   D-optimality   E-optimality', &
                          '   Min SV ratio   Weakest gain     Complement     Redundancy'
    do i=1,size(blocks)
        c = metric(gain(i)%base_condition)
        if( gain(i)%base_rank < n ) c = 'Inf'
        d = metric(gain(i)%logdet)
        r = metric(gain(i)%weakest)
        if( full%rank == n .and. gain(i)%base_rank < n ) then
            d = 'Inf'
            r = 'Inf'
        end if
        write(DEV_OUT,'(2x,a14,i5,i11,7(1x,a14))') names(i),gain(i)%base_rank,gain(i)%rank_gain,adjustr(c), &
            adjustr(d),metric(gain(i)%emin_gain),adjustr(r),weak_gain(gain(i)), &
            percent(100*gain(i)%complement),percent(100*gain(i)%redundancy)
    end do
    write(DEV_OUT,'(/,a)') '# Estimated reduction in parameter uncertainty'
    write(DEV_OUT,'(a)') '# Each column gives the percentage drop in local standard deviation when that penalty is added back.'
    write(DEV_OUT,'(a)') '# Assumes appropriate weights and identifiable parameters in both fits. Columns do not add to 100%.'
    write(DEV_OUT,'(a)') '# New = newly identifiable. NA = still unidentifiable. Comparisons use fixed coordinates and weights.'
    write(DEV_OUT,'(a,*(1x,a14))') SIA_HEADER,adjustr(names)
    write(DEV_OUT,'(a)') SIA_RULE//repeat(' --------------',size(blocks))
    do j=1,n
        if( allocated(blocks(1)%labels) ) then
            parameter = blocks(1)%labels(j)
        else
            write(parameter,'(i6)') blocks(1)%ids(j)
        end if
        write(DEV_OUT,'(a)',advance='no') parameter
        do i=1,size(blocks)
            d = percent(gain(i)%reduction(j))
            if( gain(i)%reduction(j) == -2.0d0 ) d = 'New'
            write(DEV_OUT,'(1x,a14)',advance='no') adjustr(d)
        end do
        write(DEV_OUT,*)
    end do
    if( present(result) ) result = full
    return
800 write(DEV_OUT,'(a)') '# Incompatible parameter columns. Combined SIA unavailable.'
    return
900 write(DEV_OUT,'(a,i0)') '# Combined SIA decomposition failed, INFO = ',info

contains

    ! ==============================================================================
    ! subroutine rank_line
    ! Print the rank as a count and a percentage of all parameter directions.
    ! ==============================================================================

    subroutine rank_line(title,rank)

        character(*),intent(in)     :: title
        integer,intent(in)          :: rank
        ! --------------------------------------------
        character(48)               :: name
        ! --------------------------------------------------------------------------

        name = title
        write(DEV_OUT,'(2x,a48,i4," / ",i0,3x,a14)') name,rank,n,percent(100.0d0*rank/n)

    end subroutine rank_line

    ! ==============================================================================
    ! function percent
    ! Format a percentage, preserving very small nonzero values.
    ! ==============================================================================

    function percent(x) result(label)

        real(DEVDP),intent(in)      :: x
        character(14)               :: label
        ! --------------------------------------------------------------------------

        label = adjustr('NA            ')
        if( x >= 0.0d0 ) then
            if( x >= 1.0d9 .or. (x > 0.0d0 .and. x < 0.005d0) ) then
                write(label,'(es13.4,"%")') x
            else
                write(label,'(f13.2,"%")') x
            end if
        end if

    end function percent

    ! ==============================================================================
    ! function weak_gain
    ! Report the relative increase in the smallest singular value.
    ! ==============================================================================

    function weak_gain(g) result(label)

        type(SIA_GAIN),intent(in)    :: g
        character(14)               :: label
        ! --------------------------------------------------------------------------

        label = percent(100*(g%weakest-1))
        if( full%rank == n .and. g%base_rank < n ) label = adjustr('Inf           ')

    end function weak_gain

    ! ==============================================================================
    ! function metric
    ! Format a nonnegative metric. Negative values denote unavailable results.
    ! ==============================================================================

    function metric(x) result(label)

        real(DEVDP),intent(in)      :: x
        character(14)               :: label
        ! --------------------------------------------------------------------------

        label = adjustr('NA            ')
        if( x >= 0.0d0 ) write(label,'(es14.6)') x

    end function metric

    ! ==============================================================================
    ! function condition
    ! Report an infinite condition number for a rank-deficient fit.
    ! ==============================================================================

    function condition(fit) result(label)

        type(SIA_SPECTRUM),intent(in)    :: fit
        character(14)                   :: label
        ! --------------------------------------------------------------------------

        label = adjustr('Inf           ')
        if( fit%rank == n ) label = metric(fit%sigma(1)/fit%sigma(n))

    end function condition

end subroutine ffdev_sia_compare

! ==============================================================================
! subroutine ffdev_sia_diagnostics
! Report sensitivities, singular modes and parameter correlations. Optionally
! retain a compact Jacobian for the combined analysis.
! ==============================================================================

subroutine ffdev_sia_diagnostics(jac,ids,numerical,summary,normalizer,labels)

    character(*),optional,intent(in)        :: labels(:)
    real(DEVDP),optional,intent(in)         :: normalizer

    real(DEVDP),intent(inout)               :: jac(:,:)
    integer,intent(in)                      :: ids(:)
    logical,intent(in)                      :: numerical
    type(SIA_BLOCK),optional,intent(out)    :: summary
    ! --------------------------------------------
    integer                                 :: m,n,i,j,info,rank
    real(DEVDP),allocatable                 :: norms(:),sigma(:),vt(:,:),scorr(:,:),pcorr(:,:)
    real(DEVDP)                             :: tol,vif,rel_tol,denom,fraction
    character(4)                            :: mode_type
    character(13)                           :: rel_sigma
    character(16)                           :: vif_value
    character(6)                            :: isf_value,angle_value
    character(16)                           :: sensitivity_pair,estimate_pair
    logical,allocatable                     :: identifiable(:)
    character(len(SIA_HEADER))              :: row(size(ids))
    ! --------------------------------------------------------------------------

    m = size(jac,1)
    n = size(jac,2)
    denom = 1
    if( present(normalizer) ) denom = normalizer
    allocate(norms(n),sigma(n),vt(n,n),identifiable(n))
    do j=1,n
        norms(j) = norm2(jac(:,j))/sqrt(denom)
        if( present(labels) ) then
            row(j) = labels(j)
        else
            write(row(j),'(i6)') ids(j)
        end if
    end do
    ! DGESVD overwrites jac before the sensitivity table can be printed.
    allocate(scorr(n,n),pcorr(n,n))
    call correlations(jac,norms > 0.0d0,scorr)

    ! Request all right singular vectors, including the null space when m < n.
    call ffdev_sia_svd(jac,sigma,vt,info)
    if( info /= 0 ) then
        write(DEV_OUT,'(a,i0)') '# SIA failed. DGESVD INFO = ',info
        return
    end if

    ! The left singular vectors cancel in J^T J. Keep all modes until
    ! the stacked fit sets a common numerical rank tolerance.
    if( present(summary) ) then
        summary%normalizer = denom
        summary%nobs = m
        summary%numerical = numerical
        summary%ids = ids
        allocate(summary%rows(min(m,n),n))
        do i=1,min(m,n)
            summary%rows(i,:) = sigma(i)*vt(i,:)
        end do
    end if

    ! Only the penalty report uses normalized singular values.
    sigma = sigma/sqrt(denom)
    rel_tol = epsilon(1.0d0)*max(m,n)
    ! Central differences have a higher noise floor than analytical energy rows.
    if( numerical ) rel_tol = max(rel_tol,sqrt(epsilon(1.0d0)))
    tol = rel_tol*sigma(1)
    rank = count(sigma > tol)

    ! Keep the original right singular vectors for the weak and null modes.
    do i=1,rank
        jac(i,:) = vt(i,:)*(sigma(1)/sigma(i))
    end do
    ! Covariance is proportional to V diag(1/sigma**2) V^T. A parameter
    ! with a component in the null space has unbounded variance.
    do j=1,n
        identifiable(j) = norms(j) > 0.0d0 .and. norm2(vt(rank+1:n,j)) <= rel_tol
    end do
    call correlations(jac(:rank,:),identifiable,pcorr)

    write(DEV_OUT,'(/,a)') '# Parameter Sensitivity and Identifiability Summary'
    write(DEV_OUT,'(a)') '# L2Norm = sensitivity norm, VIF = uncentered variance inflation factor'
    write(DEV_OUT,'(a)') '# ISF[%] = 100/sqrt(VIF), Angle = asin(ISF/100) in degrees, ISM = L2Norm*ISF/100'
    write(DEV_OUT,'(a)') '# MaxCorr = strongest signed sensitivity correlation, CorrID = corresponding global ID'
    write(DEV_OUT,'(a)') '# MaxPCorr = strongest signed parameter estimate correlation, PCorrID = corresponding global ID'
    write(DEV_OUT,'(a,2(1x,a16),2(1x,a6),1x,a16,2(1x,a8,1x,a7))') SIA_HEADER, &
        'L2Norm','VIF','ISF[%]','Angle','ISM','MaxCorr','CorrID','MaxPCorr','PCorrID'
    write(DEV_OUT,'(a)') SIA_RULE//repeat(' ----------------',2)// &
        ' ------ ------ ---------------- -------- ------- -------- -------'
    do j=1,n
        fraction = 0.0d0
        if( identifiable(j) ) then
            vif = ((norms(j)/sigma(1))*norm2(jac(:rank,j)))**2
            vif = max(1.0d0,vif)
            fraction = 1.0d0/sqrt(vif)
            write(vif_value,'(f16.2)') vif
        else
            write(vif_value,'(a16)') 'Inf'
        end if
        if( norms(j) > 0.0d0 ) then
            write(isf_value,'(f6.1)') 100.0d0*fraction
            write(angle_value,'(f6.1)') asin(fraction)/DEV_D2R
        else
            write(isf_value,'(a6)') 'NA'
            angle_value = isf_value
        end if

        call strongest_pair(scorr(:,j),norms > 0.0d0,j,sensitivity_pair)
        call strongest_pair(pcorr(:,j),identifiable,j,estimate_pair)
        write(DEV_OUT,'(a,1x,es16.8,3(1x,a),1x,es16.8,2(1x,a))') row(j),norms(j),vif_value, &
            isf_value,angle_value,norms(j)*fraction,sensitivity_pair,estimate_pair
    end do

    write(DEV_OUT,'(/,a)') '# Pairwise sensitivity correlation (uncentered)'
    call print_correlations(norms > 0.0d0,scorr)

    write(DEV_OUT,'(/,a,es16.8)') '# SVD rank tolerance = ',tol
    write(DEV_OUT,'(a,i0,a,i0)') '# Numerical rank = ',rank,' of ',n
    write(DEV_OUT,'(a,f6.2,a)') '# Identifiable combinations = ',100.0d0*rank/n,'%'
    if( rank < n ) then
        write(DEV_OUT,'(a)') '# Condition number = Inf (rank deficient)'
    else
        write(DEV_OUT,'(a,es16.8)') '# Condition number (2-norm) = ',sigma(1)/sigma(n)
    end if
    write(DEV_OUT,'(a)') '# Mode   Singular value (including implicit zeros)'
    write(DEV_OUT,'(a)') '# ---- ----------------'
    do i=1,n
        write(DEV_OUT,'(i6,1x,es16.8)') i,sigma(i)
    end do

    write(DEV_OUT,'(/,a)') '# Parameter estimate correlation (SVD-based)'
    call print_correlations(identifiable,pcorr)

    write(DEV_OUT,'(/,a)') '# Weak and Null Directions in Parameter Space (SVD)'
    write(DEV_OUT,'(a)') '#'
    write(DEV_OUT,'(a)') '# Each row represents a unit vector in parameter space.'
    write(DEV_OUT,'(a)') '# Parameter changes along this vector have little or no'
    write(DEV_OUT,'(a)') '# effect on the weighted residuals.'
    write(DEV_OUT,'(a)') '#'
    write(DEV_OUT,'(a)') '# Components refer to parameters in their native units.'
    write(DEV_OUT,'(a,es7.1)') '# Weak: sigma/sigma_max <= ',SIA_WEAK_RATIO
    write(DEV_OUT,'(a)') '# Null: sigma <= numerical rank tolerance'
    if( rank == n .and. sigma(n) > SIA_WEAK_RATIO*sigma(1) ) then
        write(DEV_OUT,'(a)') '# The weakest mode is shown even though it exceeds the weak threshold.'
    end if
    write(DEV_OUT,'(a)') '#'
    write(DEV_OUT,'(a,40x,a)') '#','Global parameter IDs'
    write(DEV_OUT,'(a,*(1x,i8))') '# Type Mode       Sigma      RelSigma',ids
    write(DEV_OUT,'(a)') '# ---- ---- ----------- -------------'//repeat(' --------',n)

    ! DGESVD returns descending singular values. Keep the original mode indices.
    do i=n,1,-1
        if( i > rank ) then
            mode_type = 'Null'
        else
            if( i /= n .and. sigma(i) > SIA_WEAK_RATIO*sigma(1) ) exit
            mode_type = 'Weak'
        end if
        if( sigma(1) > 0.0d0 ) then
            write(rel_sigma,'(es13.4)') sigma(i)/sigma(1)
        else
            write(rel_sigma,'(a13)') 'NA'
        end if
        write(DEV_OUT,'(2x,a4,1x,i4,1x,es11.4,1x,a13,*(1x,f8.4))') mode_type,i,sigma(i),rel_sigma,vt(i,:)
    end do

contains

    ! ==============================================================================
    ! subroutine correlations
    ! ==============================================================================

    subroutine correlations(matrix,valid,corr)

        real(DEVDP),intent(out)     :: corr(:,:)

        real(DEVDP),intent(in)      :: matrix(:,:)
        logical,intent(in)          :: valid(:)
        ! --------------------------------------------
        real(DEVDP)                 :: lengths(n)
        integer                     :: a,b
        ! --------------------------------------------------------------------------

        do a=1,n
            if( .not. valid(a) ) cycle
            lengths(a) = norm2(matrix(:,a))
            do b=1,a
                if( .not. valid(b) ) cycle
                corr(a,b) = dot_product(matrix(:,a)/lengths(a),matrix(:,b)/lengths(b))
                corr(b,a) = corr(a,b)
            end do
        end do

    end subroutine correlations

    ! ==============================================================================
    ! subroutine strongest_pair
    ! ==============================================================================

    subroutine strongest_pair(values,valid,column,pair)

        real(DEVDP),intent(in)      :: values(:)
        logical,intent(in)          :: valid(:)
        integer,intent(in)          :: column
        character(*),intent(out)    :: pair
        ! --------------------------------------------
        integer                     :: k,partner
        ! --------------------------------------------------------------------------

        ! Skip undefined correlations and keep the first partner in a tie.
        partner = 0
        if( valid(column) ) then
            do k=1,n
                if( k == column .or. .not. valid(k) ) cycle
                if( partner > 0 ) then
                    if( abs(values(k)) <= abs(values(partner)) ) cycle
                end if
                partner = k
            end do
        end if
        if( partner > 0 ) then
            write(pair,'(f8.3,1x,i7)') values(partner),ids(partner)
        else
            write(pair,'(a8,1x,a7)') 'NA','NA'
        end if

    end subroutine strongest_pair

    ! ==============================================================================
    ! subroutine print_correlations
    ! ==============================================================================

    subroutine print_correlations(valid,corr)

        real(DEVDP),intent(in)      :: corr(:,:)

        logical,intent(in)          :: valid(:)
        ! --------------------------------------------
        integer                     :: a,b
        ! --------------------------------------------------------------------------

        write(DEV_OUT,'(a,*(i7))') SIA_HEADER,ids
        write(DEV_OUT,'(a)') SIA_RULE//repeat(' ------',n)
        do a=1,n
            write(DEV_OUT,'(a)',advance='no') row(a)
            do b=1,n
                if( valid(a) .and. valid(b) ) then
                    write(DEV_OUT,'(f7.3)',advance='no') corr(a,b)
                else
                    write(DEV_OUT,'(a7)',advance='no') 'NA'
                end if
            end do
            write(DEV_OUT,*)
        end do

    end subroutine print_correlations

end subroutine ffdev_sia_diagnostics

! ==============================================================================

end module ffdev_sia_analysis
