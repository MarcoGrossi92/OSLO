program cvode_session_test
  use oslo
  use oslo_test_support
  implicit none
  real(R8), parameter :: RTOL = 1.e-6_R8, OSC_RTOL = 1.e-8_R8
  real(R8), parameter :: RT(NROB) = 1.e-6_R8
  real(R8), parameter :: AT(NROB) = [1.e-12_R8, 1.e-18_R8, 1.e-12_R8]
  real(R8), parameter :: OSC_RT(2) = 1.e-8_R8, OSC_AT(2) = 1.e-10_R8
  type(cvode_session_t) :: chemistry, oscillator_session
  real(R8) :: y(NROB), y_osc(2), t, tout
  integer :: err

  call chemistry%initialize(NROB, err, RT=RTOL, AT=AT)
  call check(err == 0, 'initialize chemistry session')
  call oscillator_session%initialize(2, err, RT=OSC_RTOL, AT=OSC_AT)
  call check(err == 0, 'initialize oscillator session')

  y = [1._R8, 0._R8, 0._R8]
  t = 0._R8
  tout = ROB_TIMES(1)
  call chemistry%run(t, tout, y, robertson, err)
  call check(err >= 0, 'first Robertson integration succeeds')
  call check(error_ratio(y, ROB_REF(:,1), RT, AT) <= 50._R8, 'first Robertson result is within tolerance')

  y_osc = [1._R8, 0._R8]
  t = 0._R8
  tout = 1._R8
  call oscillator_session%run(t, tout, y_osc, oscillator, err)
  call check(err >= 0, 'independent oscillator integration succeeds')
  call check(error_ratio(y_osc, [cos(tout), -sin(tout)], OSC_RT, OSC_AT) <= 50._R8, &
             'independent oscillator result is within tolerance')

  t = ROB_TIMES(1)
  tout = ROB_TIMES(2)
  call chemistry%advance(tout, y, robertson, err)
  call check(err >= 0, 'continued Robertson integration succeeds')
  call check(error_ratio(y, ROB_REF(:,2), RT, AT) <= 50._R8, 'continued Robertson result is within tolerance')

  y = 0._R8
  t = 0._R8
  tout = 1._R8
  call chemistry%run(t, tout, y, unit_rhs, err)
  call check(err >= 0, 'session reinitializes with a new right-hand side')
  call check(maxval(abs(y - 1._R8)) <= 1.e-8_R8, 'session uses the new right-hand side and initial state')

  call chemistry%run(t, tout, y_osc, unit_rhs, err)
  call check(err == CVODE_SESSION_INVALID, 'session rejects a state with the wrong dimension')

  call chemistry%destroy()
  call chemistry%run(t, tout, y, unit_rhs, err)
  call check(err == CVODE_SESSION_INVALID, 'destroyed session cannot be run')
  call oscillator_session%destroy()
  call test_summary()

contains

  subroutine unit_rhs(n, x, state, derivative)
    integer, intent(in) :: n
    real(R8), intent(in) :: x, state(n)
    real(R8), intent(out) :: derivative(n)
    derivative = 1._R8
  end subroutine unit_rhs

end program cvode_session_test
