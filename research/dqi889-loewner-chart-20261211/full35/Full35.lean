import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace GVQCC.Full35

variable {K : Type*} [Field K]

theorem boundaryRatio (u h m k : K) (hk : k ≠ 0) :
    (h * u + m * k) / k = h * (u / k) + m := by
  field_simp

theorem orientedShearRatio (u v s d : K) (hu : u ≠ 0) (hd : d ≠ 0) :
    (v + s * u) / (d * u) = (v / u + s) / d := by
  field_simp

theorem compensateRowGauge (u v p q a b : K) :
    (p * a) * (v * b) + (q * b) * (u * a) = (a * b) * (p * v + q * u) := by
  ring

theorem undoShear (h₂ : ∀ a : K, a + a = 0) (u v s d : K) (hd : d ≠ 0) :
    let a := d * u
    let b := v + s * u
    (a / d, b + s * (a / d)) = (u, v) := by
  have h : d * u / d = u := by
    rw [mul_comm d u, mul_div_cancel_right₀ _ hd]
  simp [h, add_assoc, h₂]

theorem transportNonzero (u v s d : K) (hd : d ≠ 0) (h : u ≠ 0 ∨ v ≠ 0) :
    d * u ≠ 0 ∨ v + s * u ≠ 0 := by
  by_cases hu : u = 0
  · right
    simpa [hu] using h.resolve_left (fun hn => hn hu)
  · exact Or.inl (mul_ne_zero hd hu)

theorem towerNorm (h₂ : ∀ a : K, a + a = 0) (r w : K) :
    (r + w) * (r + w + 1) = r ^ 2 + r + w * (w + 1) := by
  calc
    _ = r ^ 2 + r + w * (w + 1) + (r * w + r * w) := by ring
    _ = _ := by rw [h₂, add_zero]

theorem preferredRowOne (i n : Nat) (hn : n ≤ i) :
    (1 + n < 2 + (i - n) ↔ n ≤ i / 2) ∧
    (2 + n < 1 + (i - n) ↔ n < i / 2) ∧
    (n < 3 + (i - n) ↔ n ≤ i / 2 + 1) := by
  omega

theorem actualPivot (preferred previous pole : Bool) :
    (pole ^^ (preferred ^^ previous) ^^ previous) =
      (if pole then !preferred else preferred) := by
  cases preferred <;> cases previous <;> cases pole <;> decide

theorem rotateHistory (head link scratch : Nat) :
    let forward := (link, scratch, head)
    (forward.2.2, forward.1, forward.2.1) = (head, link, scratch) := rfl

#print axioms boundaryRatio
#print axioms orientedShearRatio
#print axioms compensateRowGauge
#print axioms undoShear
#print axioms transportNonzero
#print axioms towerNorm
#print axioms preferredRowOne
#print axioms actualPivot
#print axioms rotateHistory

end GVQCC.Full35
