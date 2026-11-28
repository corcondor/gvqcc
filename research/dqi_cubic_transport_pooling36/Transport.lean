import Mathlib

namespace CubicTransportPooling36

variable {K : Type*} [CommRing K]

/-- The local residual after the quadratic shift filter. -/
def qres (g h a b c : K) : K := c + g*b + h*a

/-- Composition of E+1 with the quadratic filter. In characteristic two
this is the cubic annihilator (X+1)*(X^2+g*X+h). -/
theorem compose_filter (g h a b c d : K) :
    qres g h b c d + qres g h a b c =
      d + (g+1)*c + (g+h)*b + h*a := by
  unfold qres
  ring

theorem cubic_ghost_residual (g h a b c d : K)
    (hh : d + (g+1)*c + (g+h)*b + h*a = 0) :
    qres g h b c d + qres g h a b c = 0 := by
  rw [compose_filter, hh]

/-- Undo an elementary triangular update. -/
theorem shear_inverse (g h a b c : K) :
    qres g h a b c - g*b - h*a = c := by
  unfold qres
  ring

theorem first_three_injective (g h a b c a' b' c' : K)
    (ha : a = a') (hb : b = b')
    (hc : qres g h a b c = qres g h a' b' c') : c = c' := by
  subst a'
  subst b'
  have he := congrArg (fun x : K => x - g*b - h*a) hc
  simpa only [shear_inverse] using he

/-- Systematic projection preserves every nonzero vector in the exact chart. -/
theorem pure_ghost_projection {A B : Type*} [AddMonoid A] [Zero B]
    (T : B → A) (hz : T 0 = 0) (a : A) :
    a + T 0 = a := by rw [hz, add_zero]

theorem hmr_distributes (m a b : Bool) :
    (m && (a ^^ b)) = ((m && a) ^^ (m && b)) := by
  cases m <;> cases a <;> cases b <;> rfl

theorem chart_saving : 2 * (9951 - 9032) = (1838 : Nat) := by decide

theorem static_budget : 317994 - 36 + (36 - 2) = (317992 : Nat) := by decide

#print axioms compose_filter
#print axioms cubic_ghost_residual
#print axioms shear_inverse
#print axioms first_three_injective
#print axioms pure_ghost_projection
#print axioms hmr_distributes
#print axioms chart_saving
#print axioms static_budget
end CubicTransportPooling36
