module fusion_pb_source_bridge_fortran
  !! ISO_C_BINDING wrapper for the node-wise pB source composition bridge.
  !! The caller owns the reaction-measure weights and each node's available
  !! CM energy; this module only checks shapes and mirrors the C layouts.
  use, intrinsic :: iso_c_binding, only : c_double, c_int, c_ptr, c_loc
  use fusion_pb_birth_fortran, only : fusion_pb_birth_v1, &
       PB11_STATUS_OK, PB11_STATUS_NULL_OUTPUT, PB11_STATUS_INVALID_ARGUMENT, &
       PB11_STATUS_OUT_OF_RANGE, PB11_STATUS_NUMERICAL_FAILURE, &
       PB11_STATUS_EXCEPTION, PB11_STATUS_UNKNOWN_METHOD
  implicit none
  private

  public :: PB11_STATUS_OK
  public :: PB11_STATUS_NULL_OUTPUT
  public :: PB11_STATUS_INVALID_ARGUMENT
  public :: PB11_STATUS_OUT_OF_RANGE
  public :: PB11_STATUS_NUMERICAL_FAILURE
  public :: PB11_STATUS_EXCEPTION
  public :: PB11_STATUS_UNKNOWN_METHOD
  integer(c_int), parameter, public :: FUSION_PB_UNRESOLVED_REPORT_ONLY = 0_c_int
  integer(c_int), parameter, public :: FUSION_PB_UNRESOLVED_REJECT = 1_c_int
  public :: fusion_pb_source_energy_grid
  public :: fusion_pb_source_energy_grid_policy

  type, bind(C), public :: fusion_pb_source_energy_node_v1
     real(c_double) :: relative_energy_J
     real(c_double) :: available_energy_J
     real(c_double) :: quadrature_weight
  end type fusion_pb_source_energy_node_v1

  type, bind(C), public :: fusion_pb_source_energy_v1
     type(fusion_pb_birth_v1) :: source
     real(c_double) :: reaction_weight
     real(c_double) :: available_energy_weighted_J
     real(c_double) :: alpha0_peak_fraction
     real(c_double) :: narrow_remainder_fraction
     real(c_double) :: other_remainder_fraction
     real(c_double) :: continuum_extrapolated_fraction
     integer(c_int) :: node_count
  end type fusion_pb_source_energy_v1

  interface
     function c_fusion_pb_source_energy_grid(continuation, pb_low, node_count, &
          nodes, q_J, narrow_peak, continuum_scale, low_alpha1_fraction, &
          broad_mode, fsci_policy, cutoff_J, k, phase, nq, ncos, cells, &
          edges, birth, out) bind(C, &
          name="fusion_c_pb_source_energy_grid") result(status)
       import :: c_double, c_int, c_ptr
       integer(c_int), value :: continuation, pb_low, node_count
       type(c_ptr), value :: nodes
       real(c_double), value :: q_J, narrow_peak, continuum_scale
       real(c_double), value :: low_alpha1_fraction
       integer(c_int), value :: broad_mode, fsci_policy
       real(c_double), value :: cutoff_J, k, phase
       integer(c_int), value :: nq, ncos, cells
       type(c_ptr), value :: edges, birth, out
       integer(c_int) :: status
     end function c_fusion_pb_source_energy_grid
     function c_fusion_pb_source_energy_grid_policy(continuation, pb_low, node_count, &
          nodes, q_J, narrow_peak, continuum_scale, low_alpha1_fraction, &
          broad_mode, fsci_policy, cutoff_J, k, phase, nq, ncos, cells, &
          edges, birth, unresolved_policy, unresolved_tolerance, out) bind(C, &
          name="fusion_c_pb_source_energy_grid_policy") result(status)
       import :: c_double, c_int, c_ptr
       integer(c_int), value :: continuation, pb_low, node_count
       type(c_ptr), value :: nodes
       real(c_double), value :: q_J, narrow_peak, continuum_scale
       real(c_double), value :: low_alpha1_fraction
       integer(c_int), value :: broad_mode, fsci_policy
       real(c_double), value :: cutoff_J, k, phase
       integer(c_int), value :: nq, ncos, cells
       type(c_ptr), value :: edges, birth
       integer(c_int), value :: unresolved_policy
       real(c_double), value :: unresolved_tolerance
       type(c_ptr), value :: out
       integer(c_int) :: status
     end function c_fusion_pb_source_energy_grid_policy
  end interface

contains

  subroutine clear_birth(out)
    type(fusion_pb_birth_v1), intent(out) :: out

    out%mapped_number = 0.0_c_double
    out%mapped_energy_J = 0.0_c_double
    out%below_number = 0.0_c_double
    out%below_energy_J = 0.0_c_double
    out%above_number = 0.0_c_double
    out%above_energy_J = 0.0_c_double
    out%number_residual = 0.0_c_double
    out%energy_residual_J = 0.0_c_double
    out%alpha0_fraction = 0.0_c_double
    out%low_alpha1_fraction = 0.0_c_double
    out%broad_alpha1_fraction = 0.0_c_double
    out%primary_alpha0_energy_J = 0.0_c_double
    out%secondary_min_J = 0.0_c_double
    out%secondary_max_J = 0.0_c_double
  end subroutine clear_birth

  subroutine clear_energy(out)
    type(fusion_pb_source_energy_v1), intent(out) :: out

    call clear_birth(out%source)
    out%reaction_weight = 0.0_c_double
    out%available_energy_weighted_J = 0.0_c_double
    out%alpha0_peak_fraction = 0.0_c_double
    out%narrow_remainder_fraction = 0.0_c_double
    out%other_remainder_fraction = 0.0_c_double
    out%continuum_extrapolated_fraction = 0.0_c_double
    out%node_count = 0_c_int
  end subroutine clear_energy

  subroutine fusion_pb_source_energy_grid(continuation, pb_low, node_count, &
       nodes, q_J, narrow_peak, continuum_scale, low_alpha1_fraction, &
       broad_mode, fsci_policy, cutoff_J, k, phase, nq, ncos, cells, &
       edges_J, birth, out, status)
    integer(c_int), intent(in) :: continuation, pb_low, node_count
    type(fusion_pb_source_energy_node_v1), intent(in), target, contiguous :: &
         nodes(:)
    real(c_double), intent(in) :: q_J, narrow_peak, continuum_scale
    real(c_double), intent(in) :: low_alpha1_fraction
    integer(c_int), intent(in) :: broad_mode, fsci_policy
    real(c_double), intent(in) :: cutoff_J, k, phase
    integer(c_int), intent(in) :: nq, ncos, cells
    real(c_double), intent(in), target, contiguous :: edges_J(:)
    real(c_double), intent(out), target, contiguous :: birth(:)
    type(fusion_pb_source_energy_v1), intent(out), target :: out
    integer(c_int), intent(out) :: status

    type(c_ptr) :: nodes_ptr, edges_ptr, birth_ptr, out_ptr

    call clear_energy(out)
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
    status = c_fusion_pb_source_energy_grid(continuation, pb_low, node_count, &
         nodes_ptr, q_J, narrow_peak, continuum_scale, low_alpha1_fraction, &
         broad_mode, fsci_policy, cutoff_J, k, phase, nq, ncos, cells, &
         edges_ptr, birth_ptr, out_ptr)
    if (status /= PB11_STATUS_OK) then
       birth = 0.0_c_double
       call clear_energy(out)
    end if
  end subroutine fusion_pb_source_energy_grid

  subroutine fusion_pb_source_energy_grid_policy(continuation, pb_low, node_count, &
       nodes, q_J, narrow_peak, continuum_scale, low_alpha1_fraction, &
       broad_mode, fsci_policy, cutoff_J, k, phase, nq, ncos, cells, &
       edges_J, birth, unresolved_policy, unresolved_tolerance, out, status)
    integer(c_int), intent(in) :: continuation, pb_low, node_count
    type(fusion_pb_source_energy_node_v1), intent(in), target, contiguous :: nodes(:)
    real(c_double), intent(in) :: q_J, narrow_peak, continuum_scale, low_alpha1_fraction
    integer(c_int), intent(in) :: broad_mode, fsci_policy
    real(c_double), intent(in) :: cutoff_J, k, phase
    integer(c_int), intent(in) :: nq, ncos, cells, unresolved_policy
    real(c_double), intent(in) :: unresolved_tolerance
    real(c_double), intent(in), target, contiguous :: edges_J(:)
    real(c_double), intent(out), target, contiguous :: birth(:)
    type(fusion_pb_source_energy_v1), intent(out), target :: out
    integer(c_int), intent(out) :: status
    type(c_ptr) :: nodes_ptr, edges_ptr, birth_ptr, out_ptr

    call clear_energy(out)
    birth = 0.0_c_double
    status = PB11_STATUS_INVALID_ARGUMENT
    if (node_count < 1_c_int .or. cells < 1_c_int) return
    if (size(nodes, kind=c_int) /= node_count) return
    if (size(edges_J, kind=c_int) /= cells + 1_c_int) return
    if (size(birth, kind=c_int) /= cells) return
    nodes_ptr = c_loc(nodes(1)); edges_ptr = c_loc(edges_J(1))
    birth_ptr = c_loc(birth(1)); out_ptr = c_loc(out)
    status = c_fusion_pb_source_energy_grid_policy(continuation, pb_low, node_count, &
         nodes_ptr, q_J, narrow_peak, continuum_scale, low_alpha1_fraction, &
         broad_mode, fsci_policy, cutoff_J, k, phase, nq, ncos, cells, &
         edges_ptr, birth_ptr, unresolved_policy, unresolved_tolerance, out_ptr)
    if (status /= PB11_STATUS_OK) then
       birth = 0.0_c_double
       call clear_energy(out)
    end if
  end subroutine fusion_pb_source_energy_grid_policy

end module fusion_pb_source_bridge_fortran
