! ExCALI_v1 benchmark on the dataset written by gen_dataset.f90: accuracy and speed, single thread.
! Times ExCALI v1, or v1.1 when built with -DEXCALI_V1_1.
!
!   bench.exe <dataset.bin> [errors output file]
!
! Prints error percentiles, the pass rate and the time per problem (batch and one problem per call).
! Error = max(|dV1|, |dV2|) against the quad-precision truth (DU/TU, mu = 1).
! Pass  = both endpoint errors within 1e-10 + 1e-10*|v_true|.
! No solution = non-finite output (ExCALI_v1 refuses transfer angles within ~0.06 deg of 0 or 360 deg).
! If an output file is given, writes float64 arrays of N: |dV1|, |dV2|, status (0 solved, -1 no solution).
program bench
    use iso_fortran_env, only: int32, int64, output_unit
    use ieee_arithmetic, only: ieee_is_finite
#ifdef EXCALI_V1_1
    use excali_v1_1_mod, only: dp, excali_v1 => excali_v1_1
#else
    use excali_v1_mod, only: dp, excali_v1
#endif
    implicit none

    integer, parameter :: REPS = 5                       ! batch timing: median of REPS passes
    integer, parameter :: NQ = 5, QLIST(NQ) = [1, 10, 100, 1000, 10000]
    real(dp), parameter :: MU = 1.0_dp

    integer(int64) :: hdr(2)
    integer :: n, u, ios, i, k, iq, q, nc, c, nok, npass, nsol
    integer(int32), allocatable :: regime(:)
    real(dp), allocatable :: dirf(:), r1(:,:), r2(:,:), tof(:), v1t(:,:), v2t(:,:), hz(:), hv(:,:)
    real(dp), allocatable :: v1(:,:), v2(:,:), e1(:), e2(:), status(:), w(:)
    real(dp) :: t(REPS), best
    integer(int64) :: t0
    character(len=512) :: data_file, err_file
    logical :: ok

    call get_command_argument(1, data_file)
    call get_command_argument(2, err_file)
    if (len_trim(data_file) == 0) error stop 'usage: bench.exe <dataset.bin> [errors output file]'

    ! ---- read the dataset
    open(newunit=u, file=trim(data_file), access='stream', form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'cannot open dataset'
    read(u) hdr
    n = int(hdr(1))
    allocate(regime(n), dirf(n), r1(3,n), r2(3,n), tof(n), v1t(3,n), v2t(3,n), hz(n))
    read(u) regime
    read(u) dirf, r1, r2, tof, v1t, v2t
    read(u, pos=16_int64 + 4_int64*n + 8_int64*n*19 + 1) hz     ! orbit normal direction, +1 or -1 about z
    close(u)
    allocate(hv(3,n), v1(3,n), v2(3,n), e1(n), e2(n), status(n))
    hv = 0.0_dp
    hv(3,:) = hz
    v1 = 0.0_dp; v2 = 0.0_dp
#ifdef EXCALI_V1_1
    write(output_unit, '(a,i0,a)') 'ExCALI_v1.1 on ', n, ' problems'
#else
    write(output_unit, '(a,i0,a)') 'ExCALI_v1 on ', n, ' problems'
#endif

    ! ---- accuracy
    call excali_v1(r1, r2, tof, MU, hv, v1, v2, n)
    npass = 0; nsol = 0
    do i = 1, n
        ok = all(ieee_is_finite(v1(:,i))) .and. all(ieee_is_finite(v2(:,i)))
        e1(i) = norm2(v1(:,i) - v1t(:,i))
        e2(i) = norm2(v2(:,i) - v2t(:,i))
        status(i) = merge(0.0_dp, -1.0_dp, ok)
        if (.not. ok) then
            nsol = nsol + 1
        else if (e1(i) <= 1.0e-10_dp * (1.0_dp + norm2(v1t(:,i))) .and. &
                 e2(i) <= 1.0e-10_dp * (1.0_dp + norm2(v2t(:,i)))) then
            npass = npass + 1
        end if
    end do
    nok = n - nsol
    allocate(w(nok))
    k = 0                                                 ! errors of solved problems (a loop: no large temporaries)
    do i = 1, n
        if (status(i) == 0.0_dp) then
            k = k + 1
            w(k) = max(e1(i), e2(i))
        end if
    end do
    call heapsort(w)
    write(output_unit, '(/,a)') 'Accuracy: error = max(|dV1|, |dV2|), DU/TU, solved problems'
    write(output_unit, '(a,es10.3)') '  median   ', pct(0.5_dp)
    write(output_unit, '(a,es10.3)') '  99%      ', pct(0.99_dp)
    write(output_unit, '(a,es10.3)') '  99.9%    ', pct(0.999_dp)
    write(output_unit, '(a,es10.3)') '  99.99%   ', pct(0.9999_dp)
    write(output_unit, '(a,es10.3)') '  max      ', w(nok)
    write(output_unit, '(a,f8.3,a)') '  pass     ', 100.0_dp * npass / n, ' % of all problems'
    write(output_unit, '(a,i0)')     '  no solution ', nsol

    if (len_trim(err_file) > 0) then
        open(newunit=u, file=trim(err_file), access='stream', form='unformatted', status='replace', action='write')
        write(u) e1, e2, status
        close(u)
        write(output_unit, '(a,a)') '  errors written to ', trim(err_file)
    end if

    ! ---- speed: whole dataset in one call, median of REPS passes
    call excali_v1(r1, r2, tof, MU, hv, v1, v2, min(n, 1000))     ! warm-up
    do k = 1, REPS
        call system_clock(t0)
        call excali_v1(r1, r2, tof, MU, hv, v1, v2, n)
        t(k) = seconds_since(t0) / n * 1.0e9_dp
    end do
    call heapsort(t)
    write(output_unit, '(/,a)') 'Speed: ns per problem, single thread'
    write(output_unit, '(a,f8.1,a,i0,a)') '  batch    ', t((REPS + 1) / 2), '   (all problems in one call, median of ', REPS, ')'

    ! ---- speed: calls of Q problems, best of 3 passes
    do iq = 1, NQ
        q = QLIST(iq)
        if (q > n) exit
        nc = n / q
        best = huge(1.0_dp)
        do k = 1, 3
            call system_clock(t0)
            do c = 0, nc - 1
                call excali_v1(r1(:,c*q+1:), r2(:,c*q+1:), tof(c*q+1:), MU, hv(:,c*q+1:), v1(:,c*q+1:), v2(:,c*q+1:), q)
            end do
            best = min(best, seconds_since(t0) / (nc * q) * 1.0e9_dp)
        end do
        write(output_unit, '(a,i6,a,f8.1)') '  Q =', q, '  ', best
    end do

contains

    real(dp) function pct(p)                              ! percentile of the sorted errors w
        real(dp), intent(in) :: p
        pct = w(max(1, min(nok, nint(p * (nok - 1)) + 1)))
    end function pct

    real(dp) function seconds_since(t0)
        integer(int64), intent(in) :: t0
        integer(int64) :: t1, rate
        call system_clock(t1, rate)
        seconds_since = real(t1 - t0, dp) / real(rate, dp)
    end function seconds_since

    subroutine heapsort(x)
        real(dp), intent(inout) :: x(:)
        integer :: m, i
        real(dp) :: tmp
        m = size(x)
        do i = m / 2, 1, -1
            call sift(x, i, m)
        end do
        do i = m, 2, -1
            tmp = x(1); x(1) = x(i); x(i) = tmp
            call sift(x, 1, i - 1)
        end do
    end subroutine heapsort

    subroutine sift(x, start, last)
            real(dp), intent(inout) :: x(:)
            integer, intent(in) :: start, last
            integer :: root, child
            real(dp) :: v
            root = start
            v = x(root)
            do
                child = 2 * root
                if (child > last) exit
                if (child < last) then
                    if (x(child + 1) > x(child)) child = child + 1
                end if
                if (v >= x(child)) exit
                x(root) = x(child)
                root = child
            end do
            x(root) = v
    end subroutine sift

end program bench
