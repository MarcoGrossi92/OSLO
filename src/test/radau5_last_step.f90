! H-radau5 ends every call at t2. The step that reaches t2 is either flagged as the last one, its length set to t2 - t, or
! an ordinary step whose end, a fraction of an ulp below t2, rounds onto t2. The second happens when the test that flags
! the last step and the sum that ends the step are evaluated differently: fast floating point may evaluate the test as
! the exact remainder t + h - t2 (reassociated or fused), negative there, while the step ends at the rounded sum t + h.
! Such a call has integrated the whole interval and must succeed. A build that evaluates the two alike never meets the
! case: there the test passes with or without the guard it checks.
!
! Robertson's problem from t = 0 with the step fixed by hmax = h (h <= 1e-6, radau5's first step, and an error far below
! the tolerance: every step is h), so that the solver's step ends are t_j = fl(t_(j-1) + h). For h = 1e-7, ..., 1e-6
! and k = 1..KMAX the call ends at t2 = fl(t_k + h); where t_k + h rounded up onto t2 the last step is in the window.
!   - every call: success, t1 = t2 on return, y1 + y2 + y3 = 1 to DRIFT;
!   - every call evaluates the right-hand side at t_k, where its last step starts: otherwise the steps are not those
!     the window is computed for (another first step, for instance);
!   - for every h at least one call is in the window, otherwise the test sees nothing.

module last_step_rhs
  use oslo_test_support, only : R8, robertson
  implicit none
  real(R8) :: tmark
  logical :: seen
contains
  !> Robertson's right-hand side, recording whether the solver evaluates it at t = tmark
  subroutine robertson_marked(neq, t, y, ydot)
    integer, intent(in) :: neq
    real(R8), intent(in) :: t, y(neq)
    real(R8), intent(out) :: ydot(neq)
    if (t == tmark) seen = .true.
    call robertson(neq, t, y, ydot)
  end subroutine robertson_marked
end module last_step_rhs

program radau5_last_step
  use oslo
  use oslo_test_support
  use last_step_rhs
  implicit none
  integer, parameter :: KMAX = 64
  real(R8), parameter :: HS(10) = [1.e-7_R8, 2.e-7_R8, 3.e-7_R8, 4.e-7_R8, 5.e-7_R8, &
                                   6.e-7_R8, 7.e-7_R8, 8.e-7_R8, 9.e-7_R8, 1.e-6_R8]
  real(R8), parameter :: TOL = 1.e-6_R8, DRIFT = 1.e-12_R8
  ! Stored at each assignment, so that each sum is rounded once as the solver rounds it and the remainder below is
  ! not folded into t2 - (t + h) = 0
  real(R8), volatile :: t, tend, rem
  real(R8) :: y(NROB), t1, t2, h, drift_max
  integer :: err, i, k, nwin, nfail, nfailwin
  logical :: window, ok
  character(len=120) :: label

  call setup_odesolver(N=NROB, solver='H-radau5', RT=[(TOL, i = 1, NROB)], AT=[(TOL, i = 1, NROB)])
  write(*,'(a10,4a10,a14)') 'h', 'calls', 'window', 'failed', 'in window', 'max drift'
  do i = 1, size(HS)
    h = HS(i)
    nwin = 0; nfail = 0; nfailwin = 0; drift_max = 0._R8
    t = 0._R8
    do k = 1, KMAX
      t = t + h
      tend = t + h
      ! t2 - t_k is exact (t_k >= t2/2) and so is its difference with h, which is within a factor 2 of it (Sterbenz)
      rem = tend - t
      rem = rem - h
      window = rem > 0._R8
      if (window) nwin = nwin + 1
      y = [1._R8, 0._R8, 0._R8]
      t1 = 0._R8
      t2 = tend
      tmark = t
      seen = .false.
      call run_odesolver(NROB, t1, t2, y, robertson_marked, no_jacobian, 0, err, hmax=h)
      ok = solver_succeeded('H-radau5', err) .and. t1 == tend .and. &
           error_ratio([sum(y)], [1._R8], [0._R8], [DRIFT]) <= 1._R8
      if (error_ratio([sum(y)], [1._R8], [0._R8], [1._R8]) < huge(1._R8)) drift_max = max(drift_max, abs(sum(y) - 1._R8))
      if (.not. ok) then
        nfail = nfail + 1
        if (window) nfailwin = nfailwin + 1
      end if
      write(label,'(a,es9.2,a,i0,a,i0,a,es10.2,a,l1)') 'h = ', h, ', k = ', k, ': status ', err, ', t1 - t2 = ', &
        t1 - tend, ', in window ', window
      call check(ok, label)
      write(label,'(a,es9.2,a,i0,a)') 'h = ', h, ', k = ', k, ': no evaluation at t_k, the steps are not h'
      call check(seen, label)
    end do
    write(*,'(es10.2,4i10,es14.3)') h, KMAX, nwin, nfail, nfailwin, drift_max
    write(label,'(a,es9.2,a)') 'h = ', h, ': no call in the window, the test sees nothing'
    call check(nwin > 0, label)
  end do
  call test_summary()
end program radau5_last_step
