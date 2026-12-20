import NCV.OrbitIX
import NCV.DropIX
import NCV.KrylovIX
import NCV.PivotIX
import NCV.RotorIX

-- Hypotheses and verification boundaries.
#check NCV.OrbitIX.orbit_equivariant
#check NCV.OrbitIX.B_isAlt
#check NCV.OrbitIX.triple_gate
#check NCV.DropIX.run_eq_singleton_zero_of_span
#check NCV.KrylovIX.finrank_star_le
#check NCV.KrylovIX.linearIndependent_star
#check NCV.PivotIX.pivot
#check NCV.PivotIX.survives_of_independent
#check NCV.PivotIX.realize_split
#check NCV.RotorIX.join_eq
#check NCV.RotorIX.distinct_table
#check NCV.RotorIX.gap24
#check NCV.RotorIX.gap26

#print axioms NCV.OrbitIX.orbit_equivariant
#print axioms NCV.OrbitIX.anti_apply
#print axioms NCV.OrbitIX.anti_eq
#print axioms NCV.OrbitIX.anti_swap
#print axioms NCV.OrbitIX.anti_anti
#print axioms NCV.OrbitIX.contract_apply
#print axioms NCV.OrbitIX.B_apply
#print axioms NCV.OrbitIX.contract_rev_left
#print axioms NCV.OrbitIX.contract_rev_right
#print axioms NCV.OrbitIX.contract_exchange
#print axioms NCV.OrbitIX.contract_anti_left
#print axioms NCV.OrbitIX.contract_anti_right
#print axioms NCV.OrbitIX.B_factor
#print axioms NCV.OrbitIX.B_anti
#print axioms NCV.OrbitIX.B_exchange
#print axioms NCV.OrbitIX.B_isAlt
#print axioms NCV.OrbitIX.orbit_gate
#print axioms NCV.OrbitIX.swap12_involutive
#print axioms NCV.OrbitIX.triple_gate
#print axioms NCV.OrbitIX.pair_gate

#print axioms NCV.DropIX.length_run
#print axioms NCV.DropIX.layer_zero
#print axioms NCV.DropIX.finrank_layer_le
#print axioms NCV.DropIX.finrank_run_le
#print axioms NCV.DropIX.run_eq_replicate
#print axioms NCV.DropIX.run_eq_singleton_zero_of_span
#print axioms NCV.DropIX.run_eq_singleton_zero
#print axioms NCV.DropIX.card_upper
#print axioms NCV.DropIX.restrictUpper_bijective
#print axioms NCV.DropIX.finrank_skew
#print axioms NCV.DropIX.skew_run_eq_singleton_zero

#print axioms NCV.KrylovIX.pow_mem_span
#print axioms NCV.KrylovIX.map_pow_mem_span
#print axioms NCV.KrylovIX.finrank_map_pow_le
#print axioms NCV.KrylovIX.finrank_skew_pow_le
#print axioms NCV.KrylovIX.finrank_skew_family_le
#print axioms NCV.KrylovIX.ker_wedge_le
#print axioms NCV.KrylovIX.linearIndependent_skew_pow
#print axioms NCV.KrylovIX.linearIndependent_skew_family
#print axioms NCV.KrylovIX.star_entry
#print axioms NCV.KrylovIX.finrank_star_le
#print axioms NCV.KrylovIX.linearIndependent_star

#print axioms NCV.PivotIX.gate_constant
#print axioms NCV.PivotIX.gate_linear
#print axioms NCV.PivotIX.output_linear
#print axioms NCV.PivotIX.contrast
#print axioms NCV.PivotIX.contrast_constant
#print axioms NCV.PivotIX.pivot
#print axioms NCV.PivotIX.lift_independent
#print axioms NCV.PivotIX.minors_independent
#print axioms NCV.PivotIX.independent_layer
#print axioms NCV.PivotIX.exists_independent_layer
#print axioms NCV.PivotIX.survives_of_independent
#print axioms NCV.PivotIX.equality_star
#print axioms NCV.PivotIX.pin_star
#print axioms NCV.PivotIX.realize_factor
#print axioms NCV.PivotIX.flip_involutive
#print axioms NCV.PivotIX.realize_split

#print axioms NCV.RotorIX.binary_swap
#print axioms NCV.RotorIX.join_eq
#print axioms NCV.RotorIX.distinct_table
#print axioms NCV.RotorIX.gap24
#print axioms NCV.RotorIX.gap26
