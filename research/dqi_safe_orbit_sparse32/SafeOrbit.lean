import Std

namespace SafeOrbitSparse32

-- For a guard family of n regular predicates and one exceptional
-- predicate, each with weight 11, two additional regular zeros
-- strictly decrease the local paid count, even if the exception activates.
theorem guard_strict_gain (n z₀ z₁ e₀ e₁ : Nat)
    (h₀ : z₀ ≤ n) (h₁ : z₁ ≤ n)
    (he₀ : e₀ ≤ 1) (he₁ : e₁ ≤ 1) (hg : z₀ + 2 ≤ z₁) :
    11 * (n - z₁) + 11 * e₁ + 11 ≤ 11 * (n - z₀) + 11 * e₀ := by
  omega

theorem guard_nonincrease (n z₀ z₁ e₀ e₁ : Nat)
    (h₀ : z₀ ≤ n) (h₁ : z₁ ≤ n)
    (he₀ : e₀ ≤ 1) (he₁ : e₁ ≤ 1) (hg : z₀ + 2 ≤ z₁) :
    11 * (n - z₁) + 11 * e₁ ≤ 11 * (n - z₀) + 11 * e₀ := by
  have h := guard_strict_gain n z₀ z₁ e₀ e₁ h₀ h₁ he₀ he₁ hg
  omega

-- Local Boolean shear. In the descending recurrence transport the
-- lower-index controls are not overwritten until after this row.
-- Reverse the sequence (ascending rows) for exact inverse.
def shear (x a b : Bool) : Bool := Bool.xor (Bool.xor x a) b

theorem shear_inverse (x a b : Bool) : shear (shear x a b) a b = x := by
  cases x <;> cases a <;> cases b <;> decide

theorem shear_zero_iff (x a b : Bool) :
    shear x a b = false ↔ x = Bool.xor a b := by
  cases x <;> cases a <;> cases b <;> decide

-- CZ conjugation by a Toffoli differs by a cubic phase.
-- This is a local identity, not a claim that a matching live product
-- has been found in the full tape.
theorem cross_phase (x a b c : Bool) :
    Bool.xor (x && c) ((Bool.xor x (a && b)) && c) = ((a && b) && c) := by
  cases x <;> cases a <;> cases b <;> cases c <;> decide

-- HMR sign repayment for a clean product target.
theorem measured_return (a b m : Bool) :
    Bool.xor (m && (a && b)) ((m && a) && b) = false := by
  cases a <;> cases b <;> cases m <;> decide

end SafeOrbitSparse32

#print axioms SafeOrbitSparse32.guard_strict_gain
#print axioms SafeOrbitSparse32.guard_nonincrease
#print axioms SafeOrbitSparse32.shear_inverse
#print axioms SafeOrbitSparse32.shear_zero_iff
#print axioms SafeOrbitSparse32.cross_phase
#print axioms SafeOrbitSparse32.measured_return
