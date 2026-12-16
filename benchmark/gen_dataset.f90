! ExCALI comparison: Monte Carlo dataset: random elliptic zero-revolution Lambert problems in 8 regimes, quad-precision truth.
!
!   gen_dataset.exe [cases per regime (default 200000)] [output file (default dataset.bin)] [seed (default 1)]
!                   [number of regimes (default 8; 1 = general regime only)]
!   Build: gfortran -O2 -fopenmp gen_dataset.f90 -o gen_dataset
!   (the RNG uses exact 64-bit modular arithmetic, no integer overflow: same numbers with any compiler)
!
! Each case draws an orbit (a, e, i, RAAN, AOP), a departure true anomaly nu1 and a transfer angle dnu, with the
! ranges of its regime (see REGIME TABLE below). r1, r2 and tof are computed in quad precision and rounded to
! double. The truth velocities are then re-solved in quad precision for the ROUNDED inputs (universal-variable
! Newton iteration started at the orbit's own z = dE^2), so the truth belongs exactly to the problem the solvers
! see, not to a neighbouring one. This matters near dnu = 180 deg, where rounding r1 and r2 tilts the transfer plane.
!
! mu = 1. Both directions of motion are tested: in each regime the first half of the cases are prograde about +z
! (inclination 0 .. 90 deg) and the second half retrograde (90 .. 180 deg), so the orbit normal points into +z or
! -z. Exact gets H = hz * (0, 0, 1) (hz = +1 / -1 stored per case); ivLam gets its direction flag (+1 for
! dnu < 180 deg, -1 otherwise). Inclination stops 5e-5 deg short of 90 deg so the sign of the normal's z component
! is never in doubt.
!
! File layout (little-endian stream; regimes stored contiguously, in order 1..NREG):
!   int64 N | int64 NREG | int32 regime(N) | f64 dir(N) | r1(3,N) | r2(3,N) | tof(N) | v1(3,N) | v2(3,N)
!   | a(N) | e(N) | dnu(N) | inc(N) | tof_over_period(N) | hz(N)
!
! REGIME TABLE (defaults a = 1..10, e = 0..0.9, dnu = 1e-6 .. 2 pi - 1e-6 rad, all uniform):
!   1 general        defaults
!   2 near_circular  e = 10^U(-8, -3)
!   3 high_ecc       e = U(0.9, 0.99)
!   4 extreme_ecc    e = 1 - 10^U(-4, -2)          (0.99 .. 0.9999, close to parabolic)
!   5 short_arc      dnu = 10^U(-5, -1) rad        (0.0006 .. 5.7 deg)
!   6 near_180       dnu = pi +- 10^U(-6, -2) rad  (transfer plane nearly undefined)
!   7 near_full_rev  dnu = 2 pi - 10^U(-5, -1) rad (long way, tof close to one period)
!   8 wide_scale     a = 10^U(-2, 4)
module gen_quad
    use iso_fortran_env, only: int64, real128
    implicit none
    integer, parameter :: qp = real128
    real(qp), parameter :: PI = 3.141592653589793238462643383279502884_qp, TWO_PI = 2 * PI
    real(qp), parameter :: MU = 1.0_qp
contains

    ! Zero-revolution Lambert solve in quad precision (universal variables, Newton on z from a close start z0).
    subroutine quad_lambert(r1, r2, t, dirq, z0, v1, v2, ok)
        real(qp), intent(in) :: r1(3), r2(3), t, dirq, z0
        real(qp), intent(out) :: v1(3), v2(3)
        logical, intent(out) :: ok
        real(qp) :: rr1, rr2, A, z, h, dz, y, f, g, gd
        integer :: it
        rr1 = norm2(r1); rr2 = norm2(r2)
        A = dirq * sqrt(rr1 * rr2 + dot_product(r1, r2))      ! = sin(dnu) sqrt(r1 r2 / (1 - cos dnu))
        z = z0
        ok = .false.
        do it = 1, 40
            h = 1.0e-12_qp * max(1.0_qp, z)
            dz = tfun(z) / ((tfun(z + h) - tfun(z - h)) / (2 * h))
            z = z - dz
            if (abs(dz) <= 1.0e-28_qp * max(1.0_qp, z)) then
                ok = .true.
                exit
            end if
        end do
        ! Near z = 4 pi^2 (dnu close to 360 deg) the residual has a rounding floor of ~1e-19 relative and Newton
        ! stalls there; that is still far below double precision, so accept a tiny time residual as converged.
        if (.not. ok) ok = abs(tfun(z)) <= 1.0e-17_qp * t
        y = yfun(z)
        f = 1 - y / rr1
        g = A * sqrt(y / MU)
        gd = 1 - y / rr2
        v1 = (r2 - f * r1) / g
        v2 = (gd * r2 - r1) / g
    contains
        real(qp) function yfun(zz)
            real(qp), intent(in) :: zz
            real(qp) :: c, s
            call stumpff(zz, c, s)
            yfun = rr1 + rr2 + A * (zz * s - 1) / sqrt(c)
        end function yfun
        real(qp) function tfun(zz)                            ! time-of-flight residual
            real(qp), intent(in) :: zz
            real(qp) :: c, s, yy
            call stumpff(zz, c, s)
            yy = rr1 + rr2 + A * (zz * s - 1) / sqrt(c)
            tfun = (yy / c)**1.5_qp * s + A * sqrt(yy) - sqrt(MU) * t
        end function tfun
    end subroutine quad_lambert

    ! Stumpff functions C(z), S(z) for z >= 0 (series near 0; half-angle form keeps C accurate near z = 4 pi^2)
    subroutine stumpff(z, c, s)
        real(qp), intent(in) :: z
        real(qp), intent(out) :: c, s
        real(qp) :: q, term_c, term_s
        integer :: k
        if (z > 1.0e-2_qp) then
            q = sqrt(z)
            c = 2 * sin(q / 2)**2 / z
            s = (q - sin(q)) / q**3
        else
            c = 0; s = 0
            term_c = 0.5_qp; term_s = 1.0_qp / 6
            do k = 0, 24
                c = c + term_c; s = s + term_s
                term_c = -term_c * z / ((2*k + 3) * (2*k + 4))
                term_s = -term_s * z / ((2*k + 4) * (2*k + 5))
            end do
        end if
    end subroutine stumpff

    ! splitmix64 uniform in [0, 1)
    real(qp) function u(s)
        integer(int64), intent(inout) :: s
        integer(int64) :: z
        s = add64(s, -7046029254386353131_int64)
        z = s
        z = mul64(ieor(z, ishft(z, -30)), -4658895280553007687_int64)
        z = mul64(ieor(z, ishft(z, -27)), -7723592293110705685_int64)
        z = ieor(z, ishft(z, -31))
        u = real(ishft(z, -11), qp) * 2.0_qp**(-53)
    end function u

    ! a + b and a * b modulo 2**64 (two's complement bit patterns), from 16-bit pieces: no integer overflow,
    ! so the result does not depend on compiler flags
    pure integer(int64) function add64(a, b)
        integer(int64), intent(in) :: a, b
        integer(int64) :: t, c
        integer :: k
        add64 = 0; c = 0
        do k = 0, 3
            t = ibits(a, 16*k, 16) + ibits(b, 16*k, 16) + c
            add64 = ior(add64, ishft(iand(t, 65535_int64), 16*k))
            c = ishft(t, -16)
        end do
    end function add64

    pure integer(int64) function mul64(a, b)
        integer(int64), intent(in) :: a, b
        integer(int64) :: x(0:3), y(0:3), r(0:3), t, c
        integer :: i, j, k
        do k = 0, 3
            x(k) = ibits(a, 16*k, 16)
            y(k) = ibits(b, 16*k, 16)
        end do
        r = 0
        do i = 0, 3
            do j = 0, 3 - i
                r(i + j) = r(i + j) + x(i) * y(j)          ! each product < 2**32, each sum < 2**35
            end do
        end do
        mul64 = 0; c = 0
        do k = 0, 3
            t = r(k) + c
            mul64 = ior(mul64, ishft(iand(t, 65535_int64), 16*k))
            c = ishft(t, -16)
        end do
    end function mul64

end module gen_quad

program gen_dataset
    use iso_fortran_env, only: int32, int64, real64
    use gen_quad
    implicit none
    integer, parameter :: dp = real64, NREG = 8
    character(len=13), parameter :: NAMES(NREG) = [character(len=13) :: 'general', 'near_circular', 'high_ecc', &
        'extreme_ecc', 'short_arc', 'near_180', 'near_full_rev', 'wide_scale']

    integer :: per, n, i, unit, ios, reg, nfail, nr
    integer, allocatable :: redraws(:)
    integer(int64) :: seed
    character(len=512) :: arg, out_file
    integer(int32), allocatable :: regime(:)
    real(dp), allocatable :: dir(:), r1(:,:), r2(:,:), tof(:), v1(:,:), v2(:,:)
    real(dp), allocatable :: a_(:), e_(:), dnu_(:), inc_(:), tp_(:), shift(:), hz(:)
    logical, allocatable :: ok(:)

    per = 200000
    out_file = 'dataset.bin'
    seed = 1
    call get_command_argument(1, arg)
    if (len_trim(arg) > 0) read(arg, *) per
    call get_command_argument(2, arg)
    if (len_trim(arg) > 0) out_file = arg
    call get_command_argument(3, arg)
    if (len_trim(arg) > 0) read(arg, *) seed
    nr = NREG
    call get_command_argument(4, arg)
    if (len_trim(arg) > 0) read(arg, *) nr
    if (nr < 1 .or. nr > NREG) error stop 'number of regimes must be 1 to 8'
    if (per < 1) error stop 'cases per regime must be positive'
    n = per * nr

    allocate(regime(n), dir(n), r1(3,n), r2(3,n), tof(n), v1(3,n), v2(3,n))
    allocate(a_(n), e_(n), dnu_(n), inc_(n), tp_(n), shift(n), hz(n), ok(n), redraws(n))

    !$omp parallel do schedule(dynamic, 1000) private(reg)
    do i = 1, n
        reg = (i - 1) / per + 1
        regime(i) = reg
        hz(i) = merge(-1.0_dp, 1.0_dp, mod(i - 1, per) >= per / 2)   ! second half of each regime: retrograde
        call make_case(i, reg, dir(i), r1(:,i), r2(:,i), tof(i), v1(:,i), v2(:,i), &
                       a_(i), e_(i), dnu_(i), inc_(i), tp_(i), shift(i), ok(i), redraws(i))
    end do
    !$omp end parallel do

    nfail = count(.not. ok)
    print '(a,i0,a,i0,a)', 'Generated ', n, ' cases (', per, ' per regime).'
    print '(a,i0)', 'Cases redrawn because the quad truth could not be certified (near 360 deg): ', sum(redraws)
    print '(a,i0)', 'Cases still uncertified after 50 draws (orbit truth kept): ', nfail
    print '(a)', 'Largest relative change of the truth from re-solving for the rounded inputs, per regime:'
    do reg = 1, nr
        print '(2x,a13,es10.2)', NAMES(reg), maxval(shift((reg-1)*per+1 : reg*per))
    end do

    open(newunit=unit, file=trim(out_file), access='stream', form='unformatted', status='replace', &
         action='write', iostat=ios)
    if (ios /= 0) error stop 'cannot open output file'
    write(unit) int(n, int64), int(nr, int64)
    write(unit) regime
    write(unit) dir, r1, r2, tof, v1, v2
    write(unit) a_, e_, dnu_, inc_, tp_
    write(unit) hz
    close(unit)
    print '(a,i0,a,i0,a)', 'Directions: ', count(hz > 0), ' prograde about +z, ', count(hz < 0), ' retrograde'
    print '(a,a)', 'Wrote ', trim(out_file)

contains

    ! One Lambert problem of regime reg; case index i seeds its own random stream (results independent of threads).
    ! A case whose quad truth cannot be certified (see quad_lambert) is redrawn from the same stream; `redraws` counts it.
    subroutine make_case(i, reg, dir, r1d, r2d, tofd, v1d, v2d, a_o, e_o, dnu_o, inc_o, tp_o, shift, ok, redraws)
        integer, intent(in) :: i, reg
        real(dp), intent(out) :: dir, r1d(3), r2d(3), tofd, v1d(3), v2d(3), a_o, e_o, dnu_o, inc_o, tp_o, shift
        logical, intent(out) :: ok
        integer, intent(out) :: redraws
        integer(int64) :: s
        real(qp) :: a, e, inc, raan, aop, nu1, dnu, nu2, p, sq, rm, R(3,2)
        real(qp) :: r1q(3), r2q(3), v1q(3), v2q(3), w1(3), w2(3), E1, dE, dM, nmean, tq, dirq

        s = add64(mul64(seed, 1000003_int64), mul64(int(i, int64), -7046029254386353131_int64))
        do redraws = 0, 49
            a    = 1 + 9 * u(s)
            e    = 0.9_qp * u(s)
            inc  = (PI / 2) * (1 - 1.0e-6_qp) * u(s)
            if (hz(i) < 0) inc = PI - inc
            raan = TWO_PI * u(s)
            aop  = TWO_PI * u(s)
            nu1  = TWO_PI * u(s)
            dnu  = 1.0e-6_qp + (TWO_PI - 2.0e-6_qp) * u(s)
            select case (reg)
            case (2); e = 10.0_qp ** (-8 + 5 * u(s))
            case (3); e = 0.9_qp + 0.09_qp * u(s)
            case (4); e = 1 - 10.0_qp ** (-4 + 2 * u(s))
            case (5); dnu = 10.0_qp ** (-5 + 4 * u(s))
            case (6); dnu = PI + merge(1, -1, u(s) < 0.5_qp) * 10.0_qp ** (-6 + 4 * u(s))
            case (7); dnu = TWO_PI - 10.0_qp ** (-5 + 4 * u(s))
            case (8); a = 10.0_qp ** (-2 + 6 * u(s))
            end select
            nu2 = nu1 + dnu

            ! perifocal -> inertial rotation (first two columns)
            R(:,1) = [cos(raan)*cos(aop) - sin(raan)*sin(aop)*cos(inc), &
                      sin(raan)*cos(aop) + cos(raan)*sin(aop)*cos(inc), sin(aop)*sin(inc)]
            R(:,2) = [-cos(raan)*sin(aop) - sin(raan)*cos(aop)*cos(inc), &
                      -sin(raan)*sin(aop) + cos(raan)*cos(aop)*cos(inc), cos(aop)*sin(inc)]
            p = a * (1 - e) * (1 + e)
            sq = sqrt(MU / p)
            rm = p / (1 + e * cos(nu1))
            r1q = R(:,1) * rm * cos(nu1) + R(:,2) * rm * sin(nu1)
            w1  = R(:,1) * (-sq * sin(nu1)) + R(:,2) * sq * (e + cos(nu1))
            rm = p / (1 + e * cos(nu2))
            r2q = R(:,1) * rm * cos(nu2) + R(:,2) * rm * sin(nu2)
            w2  = R(:,1) * (-sq * sin(nu2)) + R(:,2) * sq * (e + cos(nu2))

            ! time of flight from Kepler's equation, written to avoid cancellation for short and near-full arcs
            E1 = 2 * atan2(sqrt(1 - e) * sin(nu1 / 2), sqrt(1 + e) * cos(nu1 / 2))
            dE = modulo(2 * atan2(sqrt(1 - e) * sin(nu2 / 2), sqrt(1 + e) * cos(nu2 / 2)) - E1, TWO_PI)
            dM = dE - 2 * e * cos(E1 + dE / 2) * sin(dE / 2)
            nmean = sqrt(MU / a**3)
            tq = dM / nmean
            dirq = merge(1.0_qp, -1.0_qp, dnu < PI)

            ! round to the double-precision problem the solvers get, then re-solve it in quad
            r1d = real(r1q, dp); r2d = real(r2q, dp); tofd = real(tq, dp)
            call quad_lambert(real(r1d, qp), real(r2d, qp), real(tofd, qp), dirq, dE**2, v1q, v2q, ok)
            if (ok) exit
        end do
        redraws = min(redraws, 49)
        if (.not. ok) then
            v1q = w1; v2q = w2
        end if
        shift = real(max(norm2(v1q - w1) / norm2(w1), norm2(v2q - w2) / norm2(w2)), dp)
        v1d = real(v1q, dp); v2d = real(v2q, dp)
        dir = real(dirq, dp)
        a_o = real(a, dp); e_o = real(e, dp); dnu_o = real(dnu, dp); inc_o = real(inc, dp)
        tp_o = real(dM / TWO_PI, dp)
    end subroutine make_case

end program gen_dataset
