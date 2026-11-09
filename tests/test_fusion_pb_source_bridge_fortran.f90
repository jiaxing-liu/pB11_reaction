program test_fusion_pb_source_bridge_fortran
  use, intrinsic :: iso_c_binding, only : c_double, c_int, c_size_t, c_sizeof
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
  use fusion_pb_source_bridge_fortran
  implicit none

  real(c_double), parameter :: kev = 1.602176634e-16_c_double
  real(c_double), parameter :: mev = 1.602176634e-13_c_double
  integer(c_int), parameter :: cells = 64_c_int
  integer :: failures
  real(c_double), target :: edges(cells + 1), birth(cells)
  type(fusion_pb_source_energy_node_v1), target :: nodes(2), bad_nodes(1), bad
  type(fusion_pb_source_energy_v1), target :: out
  integer(c_int) :: status
  integer :: i
  real(c_double) :: number, energy

  failures = 0
  do i = 1, cells + 1
     edges(i) = 12.0_c_double * mev * real(i - 1, c_double) / real(cells, c_double)
  end do
  nodes(1)%relative_energy_J = 148.0_c_double * kev
  nodes(1)%available_energy_J = 8.68_c_double * mev
  nodes(1)%quadrature_weight = 1.0e30_c_double
  nodes(2)%relative_energy_J = 320.0_c_double * kev
  nodes(2)%available_energy_J = 8.95_c_double * mev
  nodes(2)%quadrature_weight = 0.7e30_c_double
  birth = -1.0_c_double

  call fusion_pb_source_energy_grid(1_c_int, 0_c_int, 2_c_int, nodes, &
       0.09184_c_double * mev, 0.051_c_double, 1.0_c_double, 0.20_c_double, &
       13_c_int, 0_c_int, 0.001_c_double * mev, 0.76_c_double, 0.43_c_double, &
       8_c_int, 8_c_int, cells, edges, birth, out, status)
  call check(status == PB11_STATUS_OK, 'node-wise Fortran bridge returns OK')
  call check(out%node_count == 2_c_int .and. out%reaction_weight > 0.0_c_double, &
       'Fortran bridge reports nodes and reaction weight')
  call check(all(birth >= 0.0_c_double) .and. all(ieee_is_finite(birth)), &
       'Fortran bridge returns finite nonnegative births')
  number = out%source%mapped_number + out%source%below_number + &
       out%source%above_number
  energy = out%source%mapped_energy_J + out%source%below_energy_J + &
       out%source%above_energy_J
  call check(abs(number / (3.0_c_double * out%reaction_weight) - 1.0_c_double) &
       < 5.0e-12_c_double, 'Fortran weighted number closes')
  call check(abs(energy / out%available_energy_weighted_J - 1.0_c_double) &
       < 5.0e-12_c_double, 'Fortran weighted energy closes')
  call check(ieee_is_finite(out%alpha0_peak_fraction) .and. &
       out%alpha0_peak_fraction >= 0.0_c_double .and. &
       out%alpha0_peak_fraction <= 1.0_c_double, &
       'Fortran weighted fraction is finite')

  call fusion_pb_source_energy_grid_policy(1_c_int, 0_c_int, 2_c_int, nodes, &
       0.09184_c_double * mev, 0.051_c_double, 1.0_c_double, 0.20_c_double, &
       13_c_int, 0_c_int, 0.001_c_double * mev, 0.76_c_double, 0.43_c_double, &
       8_c_int, 8_c_int, cells, edges, birth, FUSION_PB_UNRESOLVED_REPORT_ONLY, &
       0.0_c_double, out, status)
  call check(status == PB11_STATUS_OK .and. &
       out%narrow_remainder_fraction + out%other_remainder_fraction > 0.0_c_double, &
       'Fortran report-only unresolved policy is visible')
  call fusion_pb_source_energy_grid_policy(1_c_int, 0_c_int, 2_c_int, nodes, &
       0.09184_c_double * mev, 0.051_c_double, 1.0_c_double, 0.20_c_double, &
       13_c_int, 0_c_int, 0.001_c_double * mev, 0.76_c_double, 0.43_c_double, &
       8_c_int, 8_c_int, cells, edges, birth, FUSION_PB_UNRESOLVED_REJECT, &
       0.0_c_double, out, status)
  call check(status == PB11_STATUS_OUT_OF_RANGE .and. all(birth == 0.0_c_double) .and. &
       out%reaction_weight == 0.0_c_double, 'Fortran reject policy clears unresolved source')

  bad = nodes(1)
  bad%available_energy_J = ieee_value(0.0_c_double, ieee_quiet_nan)
  bad_nodes(1) = bad
  birth = 1.0_c_double
  out%reaction_weight = -1.0_c_double
  call fusion_pb_source_energy_grid(1_c_int, 0_c_int, 1_c_int, bad_nodes, &
       0.09184_c_double * mev, 0.051_c_double, 1.0_c_double, 0.20_c_double, &
       13_c_int, 0_c_int, 0.001_c_double * mev, 0.76_c_double, 0.43_c_double, &
       8_c_int, 8_c_int, cells, edges, birth, out, status)
  call check(status == PB11_STATUS_INVALID_ARGUMENT, 'Fortran rejects NaN node')
  call check(all(birth == 0.0_c_double) .and. out%reaction_weight == 0.0_c_double, &
       'Fortran failure clears node-wise outputs')

  call check(c_sizeof(out%source) == 14_c_size_t * c_sizeof(0.0_c_double), &
       'nested source layout remains fourteen doubles')
  if (failures /= 0) error stop 1
  write(*, '(A)') 'PASS: Fortran pB source energy bridge and closure'

contains
  subroutine check(condition, message)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: message
    if (.not. condition) then
       write(*, '(A)') 'FAIL: ' // message
       failures = failures + 1
    end if
  end subroutine check
end program test_fusion_pb_source_bridge_fortran
