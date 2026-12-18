module cvode_benchmark_problem
  use, intrinsic :: iso_fortran_env, only : R8 => real64, int64
  implicit none
  integer, parameter :: NSPEC = 249
  real(R8) :: rates(NSPEC)
  integer(int64) :: rhs_calls = 0_int64

contains

  subroutine decay_rhs(n, t, y, dydt)
    integer, intent(in) :: n
    real(R8), intent(in) :: t, y(n)
    real(R8), intent(out) :: dydt(n)
    rhs_calls = rhs_calls + 1_int64
    dydt = -rates*y
  end subroutine decay_rhs

end module cvode_benchmark_problem


program cvode_benchmark
  use, intrinsic :: iso_fortran_env, only : R8 => real64, int64
  use oslo
  use cvode_benchmark_problem
  implicit none
  integer, parameter :: NOUT = 16, NREP = 3
  real(R8), parameter :: TEND = 0.16_R8
  real(R8), parameter :: RTOL(NSPEC) = 1.e-6_R8, ATOL(NSPEC) = 1.e-10_R8
  real(R8) :: seconds(3,NREP), final_ratio(3,NREP), elapsed
  integer(int64) :: counts(3,NREP), clock_rate
  integer :: rep, mode

  do rep = 1, NREP
    do mode = 1, 3
      call measure(mode, elapsed, counts(mode,rep), final_ratio(mode,rep), clock_rate)
      seconds(mode,rep) = elapsed
    end do
  end do

  write(*,'(a)') '249-species diagonal stiff decay; 16 output intervals to t=0.16; median of 3 runs'
  write(*,'(a)') 'Path                           seconds     RHS calls   max error/tolerance'
  call report('run_odesolver (fresh per call)', seconds(1,:), counts(1,:), final_ratio(1,:))
  call report('session run (ReInit each call)', seconds(2,:), counts(2,:), final_ratio(2,:))
  call report('session advance (preserve history)', seconds(3,:), counts(3,:), final_ratio(3,:))
  write(*,'(a,f8.2,a)') 'Fresh-per-call / session ReInit: ', median(seconds(1,:))/median(seconds(2,:)), 'x'
  write(*,'(a,f8.2,a)') 'Fresh-per-call / session advance: ', median(seconds(1,:))/median(seconds(3,:)), 'x'

contains

  subroutine measure(mode, elapsed, nfe, error_ratio, ticks_per_second)
    integer, intent(in) :: mode
    real(R8), intent(out) :: elapsed, error_ratio
    integer(int64), intent(out) :: nfe, ticks_per_second
    type(cvode_session_t) :: session
    real(R8) :: y(NSPEC), t, tout
    integer(int64) :: started, finished
    integer :: k, err

    do k = 1, NSPEC
      rates(k) = 10._R8**(3._R8*real(k - 1,R8)/real(NSPEC - 1,R8))
    end do
    y = 1._R8
    t = 0._R8
    rhs_calls = 0_int64

    select case (mode)
    case (1)
      call setup_odesolver(NSPEC, 'cvode', RT=RTOL, AT=ATOL)
    case (2, 3)
      call session%initialize(NSPEC, err, RT=RTOL(1), AT=ATOL)
      if (err /= 0) error stop 'session initialization failed'
    end select

    call system_clock(count_rate=ticks_per_second)
    call system_clock(count=started)
    do k = 1, NOUT
      tout = TEND*real(k,R8)/real(NOUT,R8)
      select case (mode)
      case (1)
        call run_odesolver(NSPEC, t, tout, y, decay_rhs, no_jacobian, 0, err)
      case (2)
        call session%run(t, tout, y, decay_rhs, err)
      case (3)
        if (k == 1) then
          call session%run(t, tout, y, decay_rhs, err)
        else
          call session%advance(tout, y, decay_rhs, err)
        end if
      end select
      if (err < 0) error stop 'CVODE integration failed'
      t = tout
    end do
    call system_clock(count=finished)

    elapsed = real(finished - started,R8)/real(ticks_per_second,R8)
    nfe = rhs_calls
    error_ratio = maxval(abs(y - exp(-rates*TEND))/(RTOL*abs(exp(-rates*TEND)) + ATOL))
    call session%destroy()
  end subroutine measure

  subroutine report(label, samples, rhs_samples, error_ratios)
    character(len=*), intent(in) :: label
    real(R8), intent(in) :: samples(:), error_ratios(:)
    integer(int64), intent(in) :: rhs_samples(:)
    write(*,'(a36,2x,f9.4,2x,i10,2x,es12.3)') label, median(samples), median_count(rhs_samples), &
      median(error_ratios)
  end subroutine report

  integer(int64) function median_count(values)
    integer(int64), intent(in) :: values(:)
    median_count = sum(values) - minval(values) - maxval(values)
  end function median_count

  real(R8) function median(values)
    real(R8), intent(in) :: values(:)
    median = sum(values) - minval(values) - maxval(values)
  end function median

end program cvode_benchmark
