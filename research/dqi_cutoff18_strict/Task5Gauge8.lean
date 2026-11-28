import Mathlib

namespace GVQCC.Task5Gauge8

/-- Fixed anchor, exact slope equivalence over any field. In characteristic two
subtraction is addition. This is the algebra underlying the classical sorter. -/
theorem slope_iff {K : Type*} [Field K] (r ra c ca mu : K) (h : c ≠ ca) :
    r = ra + (c - ca) * mu ↔ (r - ra) / (c - ca) = mu := by
  have hn : c - ca ≠ 0 := sub_ne_zero.mpr h
  rw [div_eq_iff hn]
  constructor <;> intro hh <;> linear_combination hh

/-- The transpose of multiplication in the trace pairing transports a
dual-coordinate vector, without identifying primal and dual coordinates. -/
theorem trace_pairing {K : Type*} [CommSemiring K] {V : Type*}
    (T : K → V) (c mu x : K) :
    T ((c * mu) * x) = T (mu * (c * x)) := by
  congr 1
  ring

/-- Strictly improving the exact support never increases the leaf count. -/
theorem max_support (n old new : ℕ) :
    n - max old new ≤ n - old := by
  have h : old ≤ max old new := le_max_left _ _
  omega

/-- Parity correction under a relative gauge change. -/
theorem relative_gauge (r a b c d : Bool) :
    (((r ^^ a) ^^ b) ^^ (a ^^ c)) ^^ (b ^^ d) = (r ^^ c) ^^ d := by
  cases r <;> cases a <;> cases b <;> cases c <;> cases d <;> rfl

/-- Boolean cubic factoring, used in the finite phase decompositions. -/
theorem cubic_factor (a b c d : Bool) :
    ((a && b && c) ^^ (a && b && d)) = (a && b && (c ^^ d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> rfl

/-- HMR measurement debt linearity; outcome is the actual coin. -/
theorem hmr_debt (m a b : Bool) :
    (m && (a ^^ b)) = ((m && a) ^^ (m && b)) := by
  cases m <;> cases a <;> cases b <;> rfl

#print axioms slope_iff
#print axioms trace_pairing
#print axioms max_support
#print axioms relative_gauge
#print axioms cubic_factor
#print axioms hmr_debt

end GVQCC.Task5Gauge8
