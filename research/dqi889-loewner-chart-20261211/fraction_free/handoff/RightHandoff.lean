import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic.Ring

namespace GVQCC.RightHandoff

variable {K : Type*} [Field K]

theorem crossAfterTwo (u₀ v₀ u₁ v₁ u v a₁ a d₁ d : K) :
    (d₁ * a₁) * (u₀ * v + v₀ * u) + (u₀ * v₁ + v₀ * u₁) * (d * a) =
      (d₁ * a₁ * u₀) * v + (d₁ * a₁ * v₀) * u + (d * (u₀ * v₁ + v₀ * u₁)) * a := by
  ring

theorem dirtyLinear (h₂ : ∀ a : K, a + a = 0) (x a y : K) :
    x * y + (x + a) * y = a * y := by
  rw [add_mul, ← add_assoc, h₂, zero_add]

theorem dirtyCross (h₂ : ∀ a : K, a + a = 0) (x y a b : K) :
    x * y + (x + a) * y + (x + a) * (y + b) + x * (y + b) = a * b := by
  calc
    _ = a * b + (x * b + x * b) + (a * y + a * y) +
          ((x * y + x * y) + (x * y + x * y)) := by ring
    _ = _ := by simp only [h₂, add_zero, zero_add]

theorem wedgeSwap (a b c d : K) : a * d + b * c = b * c + a * d := add_comm _ _

theorem secondBranch (s u v a w : Bool) (huv : (u && v) = false)
    (hw : (u && w) = (u && a)) :
    let first := true ^^ s ^^ v ^^ (s && u) ^^ (s && v)
    let other := true ^^ w ^^ s ^^ (s && u) ^^ (s && w) ^^ (s && a)
    let vOnly := w ^^ (w && v) ^^ (w && s) ^^ (w && s && u) ^^ (w && s && v)
    other = (if !s || u then !w else a) ∧ vOnly = (first && !other) := by
  cases s <;> cases u <;> cases v <;> cases a <;> cases w <;> simp_all

private def initial (s e : Bool) : Nat × Nat :=
  if s then (if e then (1, 2) else (3, 0)) else (2, 1)

private def raiseShift (d : Nat × Nat) (right : Bool) : Nat × Nat :=
  if right then (d.1, d.2 + 1) else (d.1 + 1, d.2)

theorem preferThird (s e k j : Bool) :
    let a := k ^^ (s && !e)
    let b := a ^^ j
    let d := raiseShift (raiseShift (initial s e) a) b
    let preferOther := if b then decide (d.1 ≤ d.2) else decide (d.2 < d.1)
    (k ^^ j ^^ (!s && (true ^^ k ^^ (k && j))) ^^ ((s && e) && !k && !j)) = preferOther := by
  cases s <;> cases e <;> cases k <;> cases j <;> decide

theorem chooseThird (preferOther zeroPivot zeroOther : Bool) :
    (preferOther ^^ (preferOther && zeroOther) ^^ (!preferOther && zeroPivot)) =
      (if preferOther then !zeroOther else zeroPivot) := by
  cases preferOther <;> cases zeroPivot <;> cases zeroOther <;> decide

theorem twoSlices (word : Nat) (h : word < 4096) :
    (word % 64 = 0 ∧ word / 64 % 64 = 0) ↔ word = 0 := by omega

#print axioms crossAfterTwo
#print axioms dirtyLinear
#print axioms dirtyCross
#print axioms wedgeSwap
#print axioms secondBranch
#print axioms preferThird
#print axioms chooseThird
#print axioms twoSlices

end GVQCC.RightHandoff
