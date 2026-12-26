import NCV.CardyXII
import NCV.GenusXII
import NCV.HandleXII
import NCV.SewXII

-- Check hypotheses separately from axiom dependencies.
#check NCV.CardyXII.trace_adjoint
#check NCV.CardyXII.cardy
#check NCV.CardyXII.cardy_unique
#check NCV.CardyXII.genus_insertion
#check NCV.CardyXII.genus_marked
#check NCV.GenusXII.face_charge
#check NCV.GenusXII.rim_genus
#check NCV.GenusXII.wheel_sharp
#check NCV.HandleXII.C_action
#check NCV.HandleXII.D_action
#check NCV.HandleXII.handle_eq
#check NCV.HandleXII.handle_trace
#check NCV.SewXII.rank_rectangle_add_one
#check NCV.SewXII.memory_lower_bound
#check NCV.SewXII.pair_difference
#check NCV.SewXII.rank_gram_difference_add_one

#print axioms NCV.CardyXII.iota_apply
#print axioms NCV.CardyXII.iotaStar_apply
#print axioms NCV.CardyXII.iota_central
#print axioms NCV.CardyXII.epsA_apply
#print axioms NCV.CardyXII.weightedSum_apply
#print axioms NCV.CardyXII.epsZ_apply
#print axioms NCV.CardyXII.epsA_cyclic
#print axioms NCV.CardyXII.trace_adjoint
#print axioms NCV.CardyXII.matrix_double_cut
#print axioms NCV.CardyXII.projection_apply
#print axioms NCV.CardyXII.projection_sq
#print axioms NCV.CardyXII.matrixUnit_same
#print axioms NCV.CardyXII.matrixUnit_other
#print axioms NCV.CardyXII.mem_range_iota_iff
#print axioms NCV.CardyXII.iota_injective
#print axioms NCV.CardyXII.epsA_matrixUnit_mul
#print axioms NCV.CardyXII.open_dual
#print axioms NCV.CardyXII.epsA_nondegenerate
#print axioms NCV.CardyXII.cardy
#print axioms NCV.CardyXII.weightedSum_projection_mul
#print axioms NCV.CardyXII.closed_dual
#print axioms NCV.CardyXII.epsZ_nondegenerate
#print axioms NCV.CardyXII.cardy_unique
#print axioms NCV.CardyXII.handle_apply
#print axioms NCV.CardyXII.handle_pow_apply
#print axioms NCV.CardyXII.genus_insertion
#print axioms NCV.CardyXII.genus_sum
#print axioms NCV.CardyXII.genus_marked

#print axioms NCV.GenusXII.change_eq_same_outward
#print axioms NCV.GenusXII.cyclic_switches
#print axioms NCV.GenusXII.run_charge
#print axioms NCV.GenusXII.pathCost_eq
#print axioms NCV.GenusXII.cyclic_cost
#print axioms NCV.GenusXII.face_charge
#print axioms NCV.GenusXII.hub_good_le
#print axioms NCV.GenusXII.hub_charge
#print axioms NCV.GenusXII.face_bound
#print axioms NCV.GenusXII.trivalent_counts
#print axioms NCV.GenusXII.euler_bound
#print axioms NCV.GenusXII.genus_bound
#print axioms NCV.GenusXII.genus_bound_multiple
#print axioms NCV.GenusXII.index_counts
#print axioms NCV.GenusXII.rim_genus
#print axioms NCV.GenusXII.wheel_sharp

#print axioms NCV.HandleXII.dual_involutive
#print axioms NCV.HandleXII.triples_nodup
#print axioms NCV.HandleXII.run_append
#print axioms NCV.HandleXII.C_action
#print axioms NCV.HandleXII.D_action
#print axioms NCV.HandleXII.DC_action
#print axioms NCV.HandleXII.handle_eq
#print axioms NCV.HandleXII.handle_trace

#print axioms NCV.SewXII.pair_difference
#print axioms NCV.SewXII.gram_difference
#print axioms NCV.SewXII.column_split
#print axioms NCV.SewXII.rank_scaled_rectangle_add_one
#print axioms NCV.SewXII.rank_rectangle_add_one
#print axioms NCV.SewXII.rank_rectangle
#print axioms NCV.SewXII.memory_lower_bound
#print axioms NCV.SewXII.rank_gram_difference_add_one
#print axioms NCV.SewXII.rank_gram_difference
#print axioms NCV.SewXII.rank_gram_difference_add_one_iff
#print axioms NCV.SewXII.rank_gram_difference_iff
#print axioms NCV.SewXII.gram_memory_lower_bound
