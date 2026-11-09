module fusion_pb_lab_source_bridge_fortran
  !! ISO_C_BINDING wrapper for explicit pB laboratory event-source nodes.
  use, intrinsic :: iso_c_binding, only : c_double, c_int, c_ptr, c_loc
  use fusion_products_fortran, only : fusion_birth_mapping_v1
  implicit none
  private

  integer(c_int), parameter, public :: PB11_STATUS_OK = 0_c_int
  integer(c_int), parameter, public :: PB11_STATUS_NULL_OUTPUT = 1_c_int
  integer(c_int), parameter, public :: PB11_STATUS_INVALID_ARGUMENT = 2_c_int
  integer(c_int), parameter, public :: PB11_STATUS_OUT_OF_RANGE = 3_c_int
  integer(c_int), parameter, public :: PB11_STATUS_NUMERICAL_FAILURE = 4_c_int
  integer(c_int), parameter, public :: PB11_STATUS_EXCEPTION = 5_c_int
  integer(c_int), parameter, public :: PB11_STATUS_UNKNOWN_METHOD = 6_c_int
  integer(c_int), parameter, public :: FUSION_REACTANT_CLASSICAL_BUDGET = 0_c_int
  integer(c_int), parameter, public :: FUSION_REACTANT_ON_SHELL = 1_c_int

  type, bind(C), public :: fusion_pb_lab_event_node_v1
     real(c_double) :: reactant_a_momentum_kg_m_s(3)
     real(c_double) :: reactant_b_momentum_kg_m_s(3)
     real(c_double) :: product0_direction(3)
     real(c_double) :: intermediate_q_J
     real(c_double) :: secondary_cosine
     real(c_double) :: secondary_azimuth
     real(c_double) :: reaction_weight
  end type fusion_pb_lab_event_node_v1

  type, bind(C), public :: fusion_pb_lab_source_v1
     type(fusion_birth_mapping_v1) :: source
     real(c_double) :: expected_product_lab_energy_J
     real(c_double) :: output_product_lab_energy_J
     real(c_double) :: energy_residual_J
     real(c_double) :: reaction_weight
     integer(c_int) :: node_count
     integer(c_int) :: convention
  end type fusion_pb_lab_source_v1

  type, bind(C), public :: fusion_pb_lab_event_contract_v2
     real(c_double) :: event_rate_m3_s
     real(c_double) :: branch_probability
     real(c_double) :: proton_debit_m3_s
     real(c_double) :: boron_debit_m3_s
     real(c_double) :: alpha_born_number_m3_s
     real(c_double) :: alpha_born_energy_J_m3_s
     real(c_double) :: q_energy_J_m3_s
  end type fusion_pb_lab_event_contract_v2

  type, bind(C), public :: fusion_pb_lab_source_v2
     type(fusion_pb_lab_source_v1) :: source
     real(c_double) :: events_m3_s
     real(c_double) :: proton_debit_m3_s
     real(c_double) :: boron_debit_m3_s
     real(c_double) :: alpha_born_number_m3_s
     real(c_double) :: alpha_born_energy_J_m3_s
     real(c_double) :: q_energy_J_m3_s
     integer(c_int) :: contract_valid
     integer(c_int) :: node_count
     integer(c_int) :: convention
  end type fusion_pb_lab_source_v2

  public :: fusion_pb_lab_source_grid, fusion_pb_lab_source_grid_v2

  interface
     function c_fusion_pb_lab_source_grid(convention, node_count, nodes, cells, &
          edges, birth, out) bind(C, name="fusion_c_pb_lab_source_grid") &
          result(status)
       import :: c_double, c_int, c_ptr
       integer(c_int), value :: convention, node_count
       type(c_ptr), value :: nodes
       integer(c_int), value :: cells
       type(c_ptr), value :: edges, birth, out
       integer(c_int) :: status
     end function c_fusion_pb_lab_source_grid

     function c_fusion_pb_lab_source_grid_v2(convention, node_count, nodes, contracts, cells, &
          edges, birth, out) bind(C, name="fusion_c_pb_lab_source_grid_v2") &
          result(status)
       import :: c_double, c_int, c_ptr
       integer(c_int), value :: convention, node_count
       type(c_ptr), value :: nodes, contracts
       integer(c_int), value :: cells
       type(c_ptr), value :: edges, birth, out
       integer(c_int) :: status
     end function c_fusion_pb_lab_source_grid_v2
  end interface

contains

  subroutine clear_mapping(out)
    type(fusion_birth_mapping_v1), intent(out) :: out
    out%input_number_m3_s = 0.0_c_double
    out%input_energy_W_m3 = 0.0_c_double
    out%mapped_number_m3_s = 0.0_c_double
    out%mapped_energy_W_m3 = 0.0_c_double
    out%below_number_m3_s = 0.0_c_double
    out%below_energy_W_m3 = 0.0_c_double
    out%above_number_m3_s = 0.0_c_double
    out%above_energy_W_m3 = 0.0_c_double
    out%number_residual_m3_s = 0.0_c_double
    out%energy_residual_W_m3 = 0.0_c_double
  end subroutine clear_mapping

  subroutine clear_result(out)
    type(fusion_pb_lab_source_v1), intent(out) :: out
    call clear_mapping(out%source)
    out%expected_product_lab_energy_J = 0.0_c_double
    out%output_product_lab_energy_J = 0.0_c_double
    out%energy_residual_J = 0.0_c_double
    out%reaction_weight = 0.0_c_double
    out%node_count = 0_c_int
    out%convention = 0_c_int
  end subroutine clear_result

  subroutine fusion_pb_lab_source_grid(convention, node_count, nodes, cells, &
       edges_J, birth, out, status)
    integer(c_int), intent(in) :: convention, node_count, cells
    type(fusion_pb_lab_event_node_v1), intent(in), target, contiguous :: nodes(:)
    real(c_double), intent(in), target, contiguous :: edges_J(:)
    real(c_double), intent(out), target, contiguous :: birth(:)
    type(fusion_pb_lab_source_v1), intent(out), target :: out
    integer(c_int), intent(out) :: status
    type(c_ptr) :: nodes_ptr, edges_ptr, birth_ptr, out_ptr

    call clear_result(out)
    birth = 0.0_c_double
    status = PB11_STATUS_INVALID_ARGUMENT
    if (node_count < 1_c_int .or. cells < 1_c_int) return
    if (size(nodes, kind=c_int) /= node_count) return
    if (size(edges_J, kind=c_int) /= cells + 1_c_int) return
    if (size(birth, kind=c_int) /= cells) return
    nodes_ptr = c_loc(nodes(1))
    edges_ptr = c_loc(edges_J(1))
    birth_ptr = c_loc(birth(1))
    out_ptr = c_loc(out)
    status = c_fusion_pb_lab_source_grid(convention, node_count, nodes_ptr, cells, &
         edges_ptr, birth_ptr, out_ptr)
    if (status /= PB11_STATUS_OK) then
       birth = 0.0_c_double
       call clear_result(out)
    end if
  end subroutine fusion_pb_lab_source_grid

  subroutine fusion_pb_lab_source_grid_v2(convention, node_count, nodes, contracts, cells, &
       edges_J, birth, out, status)
    integer(c_int), intent(in) :: convention, node_count, cells
    type(fusion_pb_lab_event_node_v1), intent(in), target, contiguous :: nodes(:)
    type(fusion_pb_lab_event_contract_v2), intent(in), target, contiguous :: contracts(:)
    real(c_double), intent(in), target, contiguous :: edges_J(:)
    real(c_double), intent(out), target, contiguous :: birth(:)
    type(fusion_pb_lab_source_v2), intent(out), target :: out
    integer(c_int), intent(out) :: status
    type(c_ptr) :: nodes_ptr, contracts_ptr, edges_ptr, birth_ptr, out_ptr

    out%source%source%input_number_m3_s = 0.0_c_double
    out%source%source%input_energy_W_m3 = 0.0_c_double
    out%source%source%mapped_number_m3_s = 0.0_c_double
    out%source%source%mapped_energy_W_m3 = 0.0_c_double
    out%source%source%below_number_m3_s = 0.0_c_double
    out%source%source%below_energy_W_m3 = 0.0_c_double
    out%source%source%above_number_m3_s = 0.0_c_double
    out%source%source%above_energy_W_m3 = 0.0_c_double
    out%source%source%number_residual_m3_s = 0.0_c_double
    out%source%source%energy_residual_W_m3 = 0.0_c_double
    out%source%expected_product_lab_energy_J = 0.0_c_double
    out%source%output_product_lab_energy_J = 0.0_c_double
    out%source%energy_residual_J = 0.0_c_double
    out%source%reaction_weight = 0.0_c_double
    out%source%node_count = 0_c_int
    out%source%convention = 0_c_int
    out%events_m3_s = 0.0_c_double
    out%proton_debit_m3_s = 0.0_c_double
    out%boron_debit_m3_s = 0.0_c_double
    out%alpha_born_number_m3_s = 0.0_c_double
    out%alpha_born_energy_J_m3_s = 0.0_c_double
    out%q_energy_J_m3_s = 0.0_c_double
    out%contract_valid = 0_c_int
    out%node_count = 0_c_int
    out%convention = 0_c_int
    birth = 0.0_c_double
    status = PB11_STATUS_INVALID_ARGUMENT
    if (node_count < 1_c_int .or. cells < 1_c_int) return
    if (size(nodes, kind=c_int) /= node_count .or. size(contracts, kind=c_int) /= node_count) return
    if (size(edges_J, kind=c_int) /= cells + 1_c_int) return
    if (size(birth, kind=c_int) /= cells) return
    nodes_ptr = c_loc(nodes(1))
    contracts_ptr = c_loc(contracts(1))
    edges_ptr = c_loc(edges_J(1))
    birth_ptr = c_loc(birth(1))
    out_ptr = c_loc(out)
    status = c_fusion_pb_lab_source_grid_v2(convention, node_count, nodes_ptr, contracts_ptr, cells, &
         edges_ptr, birth_ptr, out_ptr)
    if (status /= PB11_STATUS_OK) then
       birth = 0.0_c_double
       call clear_result(out%source)
       out%events_m3_s = 0.0_c_double
       out%proton_debit_m3_s = 0.0_c_double
       out%boron_debit_m3_s = 0.0_c_double
       out%alpha_born_number_m3_s = 0.0_c_double
       out%alpha_born_energy_J_m3_s = 0.0_c_double
       out%q_energy_J_m3_s = 0.0_c_double
       out%contract_valid = 0_c_int
       out%node_count = 0_c_int
       out%convention = 0_c_int
    end if
  end subroutine fusion_pb_lab_source_grid_v2

end module fusion_pb_lab_source_bridge_fortran
