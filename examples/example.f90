! Minimal ExCALI_v1.1 call: one Lambert problem, then a batch of three.
!   gfortran -cpp -O3 ../solver/excali_v1_1.F90 example.f90 -o example.exe
program example
    use excali_v1_1_mod, only: dp, excali_v1_1
    implicit none
    real(dp), parameter :: mu = 1.0_dp                    ! gravitational parameter (any consistent units)
    real(dp) :: r1(3,3), r2(3,3), dt(3), h(3,3), v1(3,3), v2(3,3)
    integer :: k

    ! One problem: Q = 1
    r1(:,1) = [1.0_dp, 0.0_dp, 0.0_dp]                    ! departure position
    r2(:,1) = [0.0_dp, 1.5_dp, 0.0_dp]                    ! arrival position
    dt(1)   = 2.0_dp                                      ! time of flight
    h(:,1)  = [0.0_dp, 0.0_dp, 1.0_dp]                    ! direction of the orbit normal (prograde about +z)
    call excali_v1_1(r1, r2, dt, mu, h, v1, v2, 1)
    print '(a,3f12.8)', 'v1 = ', v1(:,1)
    print '(a,3f12.8)', 'v2 = ', v2(:,1)

    ! Batch: Q problems in one call (columns are problems)
    r1(:,2) = [1.0_dp, 0.0_dp, 0.0_dp];  r2(:,2) = [-1.0_dp, 0.5_dp, 0.0_dp];  dt(2) = 4.0_dp
    r1(:,3) = [2.0_dp, 0.0_dp, 0.0_dp];  r2(:,3) = [0.0_dp, -2.0_dp, 0.0_dp];  dt(3) = 10.0_dp
    h(:,2) = [0.0_dp, 0.0_dp,  1.0_dp]
    h(:,3) = [0.0_dp, 0.0_dp, -1.0_dp]                    ! retrograde about +z
    call excali_v1_1(r1, r2, dt, mu, h, v1, v2, 3)
    do k = 1, 3
        print '(a,i0,a,3f12.8)', 'problem ', k, ': v1 = ', v1(:,k)
    end do
end program example
