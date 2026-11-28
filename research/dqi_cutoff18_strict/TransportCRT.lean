import Mathlib

namespace GVQCC.TransportCRT

def boundary {K : Type*} [Field K] (a b : Fin 2 → K) (v : K)
    (L M : Fin 2 → K) : (Fin 2 → K) × (Fin 2 → K) :=
  (fun i => a i + L i * v, fun i => b i + M i * v)

theorem pure_quartic_exact {K : Type*} [Field K] (a b L M : Fin 2 → K) :
    boundary a b 0 L M = (a,b) := by
  simp [boundary]

theorem pure_cubic_exact {K : Type*} [Field K] (a L M : Fin 2 → K) (v : K)
    (hnz : ∃ i, M i ≠ 0)
    (hz : boundary a 0 v L M = (0,0)) : a = 0 ∧ v = 0 := by
  obtain ⟨i,hi⟩ := hnz
  have hm : M i * v = 0 := by
    have hh := congrArg (fun p : (Fin 2 → K) × (Fin 2 → K) => p.2 i) hz
    simpa [boundary] using hh
  have hv := (mul_eq_zero.mp hm).resolve_left hi
  subst v
  constructor
  · have hh := congrArg Prod.fst hz
    simpa [boundary] using hh
  · rfl

theorem transport_inverse {K : Type*} [Field K] (x p : K) : (x+p)-p=x := by
  abel

theorem frobenius_filter {K : Type*} [Field K] (l k x0 x1 x2 x3 x4 : K)
    (h : ∀ z : K, z+z=0) :
    (x4+l*x3+k*x2)+l*(x3+l*x2+k*x1)+k*(x2+l*x1+k*x0)
      = x4 + l^2*x2 + k^2*x0 := by
  calc
    _ = x4 + l^2*x2 + k^2*x0 + (l*x3+l*x3) + (k*x2+k*x2)
        + (l*k*x1+l*k*x1) := by ring
    _ = _ := by rw [h (l*x3),h (k*x2),h (l*k*x1)]; ring

theorem projected_adjoint {K : Type*} [Field K] (w a b x y : K) :
    w*(a*x+b*y)=(w*a)*x+(w*b)*y := by ring

theorem conditional_repay (m a b : Bool) :
    Bool.xor (m && (a&&b)) (m && (a&&b)) = false := by
  cases m <;> cases a <;> cases b <;> decide

theorem fused_cost : (317976 + (48 - 2) : Nat) = 318022 := by decide

theorem joint_cost : (2*9*42+77 : Nat) = 833 := by decide

theorem root_bound_arithmetic :
    (32:ℚ)/2^60 + (1:ℚ)/2^55 = (1:ℚ)/2^54 := by norm_num

theorem fallback_bound_arithmetic :
    ((2^24:ℚ)+2)/2^72 = (1:ℚ)/2^48 + (1:ℚ)/2^71 := by norm_num

#print axioms pure_quartic_exact
#print axioms pure_cubic_exact
#print axioms transport_inverse
#print axioms frobenius_filter
#print axioms projected_adjoint
#print axioms conditional_repay
#print axioms fused_cost
#print axioms joint_cost
#print axioms root_bound_arithmetic
#print axioms fallback_bound_arithmetic
end GVQCC.TransportCRT
