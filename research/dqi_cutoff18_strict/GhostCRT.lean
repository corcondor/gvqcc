import Mathlib
namespace GVQCC.GhostCRT
variable {K : Type*} [Field K]

theorem pure_cubic (u : K) (hu : u ≠ 0) (a : K) :
    u + a * 0 ≠ 0 := by simpa using hu

theorem pure_quadratic (a v : K) (ha : a ≠ 0) (hv : v ≠ 0) :
    (0 : K) + a * v ≠ 0 := by simpa using mul_ne_zero ha hv

theorem mixed_unique_seed (u v a b : K) (hv : v ≠ 0)
    (ha : u + a * v = 0) (hb : u + b * v = 0) : a = b := by
  have h : a * v = b * v := add_left_cancel (ha.trans hb.symm)
  exact mul_right_cancel₀ hv h

theorem shear_undo (u v a z : K) (h2 : (2 : K) = 0) :
    (u + a*v + z) + a*v + z = u := by
  calc
    _ = u + 2 * (a*v + z) := by ring
    _ = u := by rw [h2, zero_mul, add_zero]

theorem physical_factor_nonzero (g2 g3 e : K)
    (h2 : g2 ≠ 0) (h3 : g3 ≠ 0) (he : e ≠ 0) :
    e * (g2*g3) ≠ 0 := mul_ne_zero he (mul_ne_zero h2 h3)

#print axioms pure_cubic
#print axioms pure_quadratic
#print axioms mixed_unique_seed
#print axioms shear_undo
#print axioms physical_factor_nonzero
end GVQCC.GhostCRT
