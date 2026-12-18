program cvode_session_copy_test
  use oslo
  implicit none
  type(cvode_session_t) :: source, destination

  destination = source
  write(*,'(a)') 'CVODE session assignment was not rejected'
  stop 1

end program cvode_session_copy_test
