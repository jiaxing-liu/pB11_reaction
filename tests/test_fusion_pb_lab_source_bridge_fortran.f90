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
  type(fusion_pb_lab_event_contract_v2), target :: contracts(2), bad_contracts(2)
  type(fusion_pb_lab_source_v1), target :: out
  type(fusion_pb_lab_source_v2), target :: out_v2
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

  contracts(1)%event_rate_m3_s = 4.0e20_c_double
  contracts(1)%branch_probability = 0.25_c_double
  contracts(1)%proton_debit_m3_s = 1.0e20_c_double
  contracts(1)%boron_debit_m3_s = 1.0e20_c_double
  contracts(1)%alpha_born_number_m3_s = 3.0e20_c_double
  contracts(1)%alpha_born_energy_J_m3_s = 2.0e4_c_double
  contracts(1)%q_energy_J_m3_s = 1.0e4_c_double
  contracts(2) = contracts(1)
  contracts(2)%branch_probability = 0.75_c_double
  contracts(2)%proton_debit_m3_s = 3.0e20_c_double
  contracts(2)%boron_debit_m3_s = 3.0e20_c_double
  contracts(2)%alpha_born_number_m3_s = 9.0e20_c_double
  contracts(2)%alpha_born_energy_J_m3_s = 6.0e4_c_double
  contracts(2)%q_energy_J_m3_s = 3.0e4_c_double
  call fusion_pb_lab_source_grid_v2(FUSION_REACTANT_CLASSICAL_BUDGET, 2_c_int, &
       nodes, contracts, cells, edges, birth, out_v2, status)
  call check(status == PB11_STATUS_OK .and. out_v2%contract_valid == 1_c_int, &
       'Fortran v2 event contract returns OK')
  call check(abs(out_v2%events_m3_s / 4.0e20_c_double - 1.0_c_double) < 5.0e-12_c_double .and. &
       abs(out_v2%alpha_born_number_m3_s / 1.2e21_c_double - 1.0_c_double) < 5.0e-12_c_double, &
       'Fortran v2 three-alpha event ledger closes')
  call check(out_v2%alpha_born_energy_J_m3_s == 8.0e4_c_double .and. &
       out_v2%q_energy_J_m3_s == 4.0e4_c_double .and. &
       out_v2%source%reaction_weight == out%reaction_weight, &
       'Fortran v2 Q and reaction weight remain separate')

  bad_contracts = contracts
  bad_contracts(2)%alpha_born_number_m3_s = 0.0_c_double
  birth = 1.0_c_double
  call fusion_pb_lab_source_grid_v2(FUSION_REACTANT_CLASSICAL_BUDGET, 2_c_int, &
       nodes, bad_contracts, cells, edges, birth, out_v2, status)
  call check(status == PB11_STATUS_INVALID_ARGUMENT .and. out_v2%contract_valid == 0_c_int .and. &
       all(birth == 0.0_c_double), 'Fortran v2 invalid contract clears outputs')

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
