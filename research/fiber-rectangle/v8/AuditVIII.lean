import NCV.KernelVIII
import NCV.GateVIII
import NCV.TransferVIII
import NCV.RingsVIII

-- Read the hypotheses before the axiom audit.
#check NCV.KernelVIII.kernel_identity
#check NCV.KernelVIII.X_eq_Y_potts
#check NCV.KernelVIII.common_eigenvector
#check NCV.GateVIII.gate_swap
#check NCV.GateVIII.network_gap
#check NCV.GateVIII.low_state_collision
#check NCV.TransferVIII.word_injective
#check NCV.TransferVIII.trace_separates
#check NCV.TransferVIII.exponential_trace

#print axioms NCV.KernelVIII.perm_pinned
#print axioms NCV.KernelVIII.pinned_sq
#print axioms NCV.KernelVIII.parity_swap
#print axioms NCV.KernelVIII.parity_eq_of_collision
#print axioms NCV.KernelVIII.parity_eq_of_lt
#print axioms NCV.KernelVIII.parity_pm
#print axioms NCV.KernelVIII.pinned_swap
#print axioms NCV.KernelVIII.Y_symm
#print axioms NCV.KernelVIII.X_eq_Y_of_lt
#print axioms NCV.KernelVIII.kernel_identity
#print axioms NCV.KernelVIII.parity_eq_of_invariant
#print axioms NCV.KernelVIII.potts_invariant
#print axioms NCV.KernelVIII.parity_eq_potts
#print axioms NCV.KernelVIII.X_eq_Y_potts
#print axioms NCV.KernelVIII.parity_mul
#print axioms NCV.KernelVIII.pathWeight_diag
#print axioms NCV.KernelVIII.diagonal_kernels
#print axioms NCV.KernelVIII.common_eigenvector
#print axioms NCV.KernelVIII.kernels_pos

#print axioms NCV.GateVIII.parity_of_edge_moves
#print axioms NCV.GateVIII.signed_sum_parity
#print axioms NCV.GateVIII.signed_sum_product
#print axioms NCV.GateVIII.partition_gap
#print axioms NCV.GateVIII.partition_gap_of_swaps
#print axioms NCV.GateVIII.gate_swap
#print axioms NCV.GateVIII.gate_eq_of_equal_port
#print axioms NCV.GateVIII.network_gap
#print axioms NCV.GateVIII.low_state_collision

#print axioms NCV.TransferVIII.trace_mul_transpose_eq_zero
#print axioms NCV.TransferVIII.trace_separates
#print axioms NCV.TransferVIII.finite_probes
#print axioms NCV.TransferVIII.large_coordinate
#print axioms NCV.TransferVIII.word_injective
#print axioms NCV.TransferVIII.word_mem
#print axioms NCV.TransferVIII.exponential_trace

#check NCV.RingsVIII.two_blocks
#check NCV.RingsVIII.trace_table
#check NCV.RingsVIII.traces_distinct
#print axioms NCV.RingsVIII.two_blocks
#print axioms NCV.RingsVIII.trace_table
#print axioms NCV.RingsVIII.traces_distinct
