import NCV.CubeXVII
import NCV.FaceXVII
import NCV.QuotientXVII
import NCV.TorusXVII

-- Check the assumptions, not just dependencies.
#check NCV.QuotientXVII.gauge_iff
#check NCV.QuotientXVII.nonextendible_witness
#check NCV.QuotientXVII.split_equiv_iff
#check NCV.FaceXVII.endomorphism_faces
#check NCV.CubeXVII.gowersMoment_eq_average_purity
#check NCV.TorusXVII.det_rectangle
#check NCV.TorusXVII.scalar_commutator_zero
#check NCV.TorusXVII.exists_phase_iff
#check NCV.TorusXVII.mixed_telescope

#print axioms NCV.CubeXVII.corner_sum
#print axioms NCV.CubeXVII.trace_eq_corners
#print axioms NCV.CubeXVII.trace_eq_cube
#print axioms NCV.CubeXVII.sum_derived_succ
#print axioms NCV.CubeXVII.gowersMoment_eq_average_purity

#print axioms NCV.FaceXVII.sum_face
#print axioms NCV.FaceXVII.decompose
#print axioms NCV.FaceXVII.diff_mul_face_eq_zero
#print axioms NCV.FaceXVII.face_orthogonal
#print axioms NCV.FaceXVII.face_idempotent
#print axioms NCV.FaceXVII.diff_eq_zero_iff
#print axioms NCV.FaceXVII.forbidden_iff
#print axioms NCV.FaceXVII.endomorphism_faces

#print axioms NCV.QuotientXVII.invisible_iff
#print axioms NCV.QuotientXVII.descend_comp
#print axioms NCV.QuotientXVII.pullback_zero
#print axioms NCV.QuotientXVII.restriction_zero_iff
#print axioms NCV.QuotientXVII.pullback_gauge_iff
#print axioms NCV.QuotientXVII.gauge_iff
#print axioms NCV.QuotientXVII.gauge_zero
#print axioms NCV.QuotientXVII.nonextendible_witness
#print axioms NCV.QuotientXVII.lift_cycles
#print axioms NCV.QuotientXVII.split_coordinates
#print axioms NCV.QuotientXVII.split_restrict
#print axioms NCV.QuotientXVII.split_invisible_iff
#print axioms NCV.QuotientXVII.split_gauge_iff
#print axioms NCV.QuotientXVII.split_equiv_iff

#print axioms NCV.TorusXVII.det_rectangle
#print axioms NCV.TorusXVII.rank_le_two
#print axioms NCV.TorusXVII.det_three
#print axioms NCV.TorusXVII.trace_commutator
#print axioms NCV.TorusXVII.scalar_commutator_zero
#print axioms NCV.TorusXVII.phase_pow_card
#print axioms NCV.TorusXVII.exists_phase_iff
#print axioms NCV.TorusXVII.mixed_factor
#print axioms NCV.TorusXVII.mixed_telescope
#print axioms NCV.TorusXVII.mixed_commuting
