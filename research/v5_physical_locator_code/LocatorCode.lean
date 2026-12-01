import Std
namespace PhysicalLocator

variable {F : Type} (zero : F) (mul add : F → F → F)

/-- A blockwise invertible frame cannot change a zero predicate. -/
theorem frame_zero (a : F → F) (inj : Function.Injective a)
    (hz : a zero = zero) (x : F) :
    a x = zero ↔ x = zero := by
  constructor
  · intro h
    apply inj
    exact h.trans hz.symm
  · intro h
    rw [h, hz]

/-- Clear the nonzero projective denominator of an affine evaluation. -/
theorem clear_denominator
    (hdistrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (u h offset invu : F)
    (hcancel : mul u (mul offset invu) = offset) :
    mul u (add h (mul offset invu)) = add (mul u h) offset := by
  rw [hdistrib, hcancel]

/-- Remove the projective denominator without changing the zero test. -/
theorem nonzero_scale
    (hnzd : ∀ a b, mul a b = zero → a = zero ∨ b = zero)
    (hmz : ∀ a, mul a zero = zero)
    (u x : F) (hu : u ≠ zero) :
    mul u x = zero ↔ x = zero := by
  constructor
  · intro h
    rcases hnzd u x h with h | h
    · exact False.elim (hu h)
    · exact h
  · intro h
    rw [h, hmz]

/-- A root-free ghost factor does not affect the support. -/
theorem root_free_ghost
    (hnzd : ∀ a b, mul a b = zero → a = zero ∨ b = zero)
    (hzm : ∀ b, mul zero b = zero)
    (P G L : F → F) (hf : ∀ u, L u = mul (P u) (G u))
    (hg : ∀ u, G u ≠ zero) (u : F) :
    L u = zero ↔ P u = zero := by
  constructor
  · intro h
    rw [hf] at h
    rcases hnzd (P u) (G u) h with h | h
    · exact h
    · exact False.elim (hg u h)
  · intro h
    rw [hf, h, hzm]

/-- In characteristic two, move one term across a linear equation. -/
theorem char2_move
    (ha : ∀ a b c, add (add a b) c = add a (add b c))
    (hz : ∀ a, add a zero = a)
    (hx : ∀ a, add a a = zero)
    (a b c : F) (h : add a b = c) :
    a = add c b := by
  rw [← h, ha, hx, hz]

/-- The cross-ratio denominator equation in characteristic two.
    Here A=c*(r+x0), B=(r+xj), and x0,xj are basis evaluation points. -/
theorem cross_ratio_linearize
    (ha : ∀ a b c, add (add a b) c = add a (add b c))
    (hc : ∀ a b, add a b = add b a)
    (hz : ∀ a, add a zero = a)
    (hx : ∀ a, add a a = zero)
    (hd : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (hdr : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c))
    (A B u xj x0 : F)
    (h : mul A (add u xj) = mul B (add u x0)) :
    mul (add A B) u = add (mul A xj) (mul B x0) := by
  rw [hd, hd] at h
  rw [hdr]
  have h1 : mul A u = add (add (mul B u) (mul B x0)) (mul A xj) :=
    char2_move zero add ha hz hx _ _ _ h
  rw [h1]
  calc
    add (add (add (mul B u) (mul B x0)) (mul A xj)) (mul B u)
      = add (add (mul B u) (add (mul B x0) (mul A xj))) (mul B u) := by rw [ha (mul B u) (mul B x0) (mul A xj)]
    _ = add (add (mul B x0) (mul A xj)) (add (mul B u) (mul B u)) := by
      rw [hc (mul B u) (add (mul B x0) (mul A xj)), ha]
    _ = add (mul A xj) (mul B x0) := by
      rw [hx, hz, hc]

/-- Resource accounting, not a complete reversible decoder. -/
theorem coordinate_count : (35 : Nat) * 12 = 420 := by decide
theorem cross_ratio_count : ((4024 : Nat) - 35 - 1) * 34 = 135592 := by decide

#print axioms frame_zero
#print axioms clear_denominator
#print axioms nonzero_scale
#print axioms root_free_ghost
#print axioms char2_move
#print axioms cross_ratio_linearize
#print axioms coordinate_count
#print axioms cross_ratio_count
end PhysicalLocator
