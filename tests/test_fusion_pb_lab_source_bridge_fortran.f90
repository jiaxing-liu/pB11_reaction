program test_fusion_pb_lab_source_bridge_fortran
  use, intrinsic :: iso_c_binding, only : c_double, c_int
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use fusion_pb_lab_source_bridge_fortran
  implicit none
  real(c_double), parameter :: kev = 1.602176634e-16_c_double
  real(c_double), parameter :: mev = 1.602176634e-13_c_double
  integer(c_int), parameter :: cells = 64_c_int
  integer :: failures, i
  real(c_double), target :: edges(cells + 1), birth(cells)
  type(fusion_pb_lab_event_node_v1), target :: nodes(2), bad_nodes(1)
  type(fusion_pb_lab_source_v1), target :: out
  integer(c_int) :: status
  real(c_double) :: number, energy

  failures = 0
  do i = 1, cells + 1
     edges(i) = 12.0_c_double * mev * real(i - 1, c_double) / real(cells, c_double)
  end do
  nodes(1)%reactant_a_momentum_kg_m_s = 0.0_c_double
  nodes(1)%reactant_b_momentum_kg_m_s = 0.0_c_double
  nodes(1)%product0_direction = 0.0_c_double
  nodes(1)%intermediate_q_J = 0.0_c_double
  nodes(1)%secondary_cosine = 0.0_c_double
  nodes(1)%secondary_azimuth = 0.0_c_double
  nodes(1)%reaction_weight = 0.0_c_double
  nodes(2) = nodes(1)
  nodes(1)%product0_direction(3) = 1.0_c_double
  nodes(1)%intermediate_q_J = 91.84_c_double * kev
  nodes(1)%reaction_weight = 1.0e20_c_double
  nodes(2)%reactant_a_momentum_kg_m_s(1) = 1.0e-20_c_double
  nodes(2)%reactant_b_momentum_kg_m_s(1) = -1.0e-20_c_double
  nodes(2)%product0_direction(1) = 1.0_c_double
  nodes(2)%intermediate_q_J = 91.84_c_double * kev
  nodes(2)%secondary_cosine = -0.25_c_double
  nodes(2)%secondary_azimuth = 0.7_c_double
  nodes(2)%reaction_weight = 0.5e20_c_double
  birth = -1.0_c_double

  call fusion_pb_lab_source_grid(FUSION_REACTANT_CLASSICAL_BUDGET, 2_c_int, &
       nodes, cells, edges, birth, out, status)
  call check(status == PB11_STATUS_OK, 'Fortran laboratory bridge returns OK')
  call check(out%node_count == 2_c_int .and. out%reaction_weight > 0.0_c_double, &
       'Fortran laboratory bridge reports nodes')
  number = out%source%mapped_number_m3_s + out%source%below_number_m3_s + &
       out%source%above_number_m3_s
  energy = out%source%mapped_energy_W_m3 + out%source%below_energy_W_m3 + &
       out%source%above_energy_W_m3
  call check(abs(number / (3.0_c_double * out%reaction_weight) - 1.0_c_double) &
       < 5.0e-12_c_double, 'Fortran laboratory number closes')
  call check(abs(energy / out%output_product_lab_energy_J - 1.0_c_double) &
       < 5.0e-12_c_double, 'Fortran laboratory energy closes')
  call check(all(ieee_is_finite(birth)) .and. all(birth >= 0.0_c_double), &
       'Fortran laboratory births are finite and nonnegative')

  bad_nodes(1) = nodes(1)
  bad_nodes(1)%product0_direction(3) = 2.0_c_double
  birth = 1.0_c_double
  out%reaction_weight = -1.0_c_double
  call fusion_pb_lab_source_grid(FUSION_REACTANT_CLASSICAL_BUDGET, 1_c_int, &
       bad_nodes, cells, edges, birth, out, status)
  call check(status == PB11_STATUS_OUT_OF_RANGE, 'Fortran rejects bad direction')
  call check(all(birth == 0.0_c_double) .and. out%reaction_weight == 0.0_c_double, &
       'Fortran laboratory failure clears outputs')
  if (failures /= 0) error stop 1
  write(*, '(A)') 'PASS: Fortran pB laboratory source bridge and closure'

contains
  subroutine check(condition, message)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: message
    if (.not. condition) then
       write(*, '(A)') 'FAIL: ' // message
       failures = failures + 1
    end if
  end subroutine check
end program test_fusion_pb_lab_source_bridge_fortran
