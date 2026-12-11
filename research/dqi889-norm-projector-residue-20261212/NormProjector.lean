import Init.Grind
import Init.Omega

namespace NormProjector

section Algebra
variable {R : Type} [Lean.Grind.CommRing R]

/-- The same padding that multiplies the denominator multiplies the remainder. -/
theorem padding_remainder (c n p h q r : R) (division : c*n = q*p+r) :
    c*(h*n) = q*(h*p)+h*r := by
  calc
    c*(h*n) = h*(c*n) := by grind
    _ = q*(h*p)+h*r := by rw [division]; grind

/-- The denominator inversion is the projector quotient in the local ring. -/
theorem high_quotient (e b u : R) (division : e = b*u) (identity_on_high : e = 1) :
    b*u = 1 := division.symm.trans identity_on_high

theorem low_quotient (e g v : R) (division : 1-e = g*v) (zero_on_low : e = 0) :
    g*v = 1 := by rw [← division, zero_on_low]; grind

/-- Clear both coprime denominators from the two local fractions. -/
theorem partial_fraction_numerator (b g n e u v : R)
    (high : b*u = e) (low : g*v = 1-e) :
    b*(n*u) + g*(n*v) = n := by
  calc
    b*(n*u) + g*(n*v) = n*(b*u)+n*(g*v) := by grind
    _ = n := by rw [high, low]; grind

/-- Horner high-word update and its inverse restore the same dividend word. -/
theorem undo_shear (x b q : R) : (x-b*q)+b*q = x := by grind

/-- Substituting the residual ratio cancels the final Schur equation. -/
theorem schur_last_residual (delta eta prev ratio : R) (h : delta*ratio = eta) :
    eta + delta*prev - delta*(prev+ratio) = 0 := by
  calc
    eta + delta*prev - delta*(prev+ratio) = eta - delta*ratio := by grind
    _ = 0 := by rw [h]; grind
end Algebra

/-- A shift of the entire residue leaves its highest retained coefficient. -/
theorem padded_coefficient {R : Type} [Zero R] (r : List R) (padding i : Nat) :
    ((List.replicate padding 0) ++ r)[padding+i]? = r[i]? := by
  induction padding generalizing i with
  | zero => simp
  | succ padding ih =>
    change ((_ :: (List.replicate padding 0 ++ r)))[padding+1+i]? = r[i]?
    rw [show padding+1+i = (padding+i)+1 by omega]
    exact ih i

/-- A bit-trace projector gives the original phase when the two branches are combined. -/
theorem trace_partition (projected phase : Bool) :
    ((projected && phase) ^^ (!projected && phase)) = phase := by
  cases projected <;> cases phase <;> decide

#print axioms padding_remainder
#print axioms high_quotient
#print axioms low_quotient
#print axioms partial_fraction_numerator
#print axioms undo_shear
#print axioms schur_last_residual
#print axioms padded_coefficient
#print axioms trace_partition

end NormProjector
