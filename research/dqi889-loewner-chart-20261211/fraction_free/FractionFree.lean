import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic.Ring

namespace GVQCC.LoewnerFractionFree

variable {K : Type*} [Field K]

/-- The structured two-node transfer, including a pair with equal values. -/
theorem affineProduct (h₂ : ∀ x : K, x + x = 0) (η τ x z y : K) :
    (η + τ * x) * (η + τ * z) + (η + τ * (y + (x + z))) * (η + τ * y) =
      (τ * τ) * ((y + x) * (y + z)) := by
  calc
    _ = (τ * τ) * ((y + x) * (y + z)) +
          ((η * η) + (η * η)) + ((η * τ * (x + z + y)) + (η * τ * (x + z + y))) := by ring
    _ = _ := by rw [h₂, h₂, add_zero, add_zero]

/-- One affine word suffices at each unconsumed node of the generic cell. -/
theorem genericPacked (h₂ : ∀ x : K, x + x = 0) (η τ x z y v : K) :
    let T := η + τ * y
    let Q := η + τ * (y + (x + z))
    let C := (η + τ * x) * (η + τ * z)
    Q * (T + v) + (τ * τ) * ((y + x) * (y + z)) = C + Q * v := by
  dsimp only
  rw [← affineProduct h₂ η τ x z y]
  calc
    _ = ((η + τ * x) * (η + τ * z) + (η + τ * (y + (x + z))) * v) +
        ((η + τ * (y + (x + z))) * (η + τ * y) +
          (η + τ * (y + (x + z))) * (η + τ * y)) := by ring
    _ = _ := by rw [h₂, add_zero]

theorem constantPacked (h₂ : ∀ x : K, x + x = 0) (η v M : K) :
    M * (η + v) + η * M = M * v := by
  calc
    _ = M * v + (M * η + M * η) := by ring
    _ = _ := by rw [h₂, add_zero]

theorem dirtyWordProduct (h₂ : ∀ x : K, x + x = 0) (dirty c v : K) :
    dirty * v + (dirty + c) * v = c * v := by rw [add_mul, ← add_assoc, h₂, zero_add]

/-- The determinant of a fraction-free leaf is the pivot times its public factor. -/
theorem leafDeterminant (a b p q r s f : K) :
    (f * a) * (p * s + q * b) - (f * b) * (p * r + q * a) =
      f * p * (a * s - b * r) := by ring

theorem leafAnnihilates (h₂ : ∀ x : K, x + x = 0) (p q : K) :
    p * q + q * p = 0 := by rw [mul_comm q p, h₂]

/-- Keeping both residual components never admits a spurious zero pair. -/
theorem residualNonzero (h₂ : ∀ x : K, x + x = 0) (a b c d t : K)
    (h : a * d + b * c ≠ 0) : a + b * t ≠ 0 ∨ c + d * t ≠ 0 := by
  by_cases ha : a + b * t = 0
  · right
    intro hc
    apply h
    have he : (a + b * t) * d + (c + d * t) * b = a * d + b * c := by
      calc
        _ = (a * d + b * c) + ((b * d * t) + (b * d * t)) := by ring
        _ = _ := by rw [h₂, add_zero]
    simpa only [ha, hc, zero_mul, zero_add] using he.symm
  · exact Or.inl ha

theorem carrierFirst (h₂ : ∀ x : K, x + x = 0) (a b c d t e f : K)
    (h : e * (a + b * t) + f * (c + d * t) = 0) :
    (e * b + f * d) * (a + b * t) = f * (a * d + b * c) := by
  calc
    _ = f * (a * d + b * c) + b * (e * (a + b * t) + f * (c + d * t)) -
          ((b * c * f) + (b * c * f)) := by ring
    _ = _ := by rw [h, h₂]; simp

theorem carrierSecond (h₂ : ∀ x : K, x + x = 0) (a b c d t e f : K)
    (h : e * (a + b * t) + f * (c + d * t) = 0) :
    (e * b + f * d) * (c + d * t) = e * (a * d + b * c) := by
  calc
    _ = e * (a * d + b * c) + d * (e * (a + b * t) + f * (c + d * t)) -
          ((a * d * e) + (a * d * e)) := by ring
    _ = _ := by rw [h, h₂]; simp

/-- The complete left coset factors out before solving the right constraints. -/
theorem absorbLeftCoset (h₂ : ∀ x : K, x + x = 0) (M ta u p q : K) :
    (q * M + p * ta) + p * (ta + M * u) = M * (q + p * u) := by
  calc
    _ = M * (q + p * u) + ((p * ta) + (p * ta)) := by ring
    _ = _ := by rw [h₂, add_zero]

theorem finalGauge (p scale : K) (h : scale ≠ 0) : scale⁻¹ * (scale * p) = p := by
  rw [← mul_assoc, inv_mul_cancel₀ h, one_mul]

theorem pivotCell (s u v : Bool) (h : (u && v) = false) :
    (true ^^ s ^^ v ^^ (s && u) ^^ (s && v)) = (u || (!s && !v)) := by
  cases s <;> cases u <;> cases v <;> simp_all

/-- The nonpivot row uses the same two shared products at the whole frontier. -/
theorem nonpivotFrontier (u v H₀ H₁ k M₀ M₁ : K) :
    u * (H₁ * v + M₁ * k) + (H₀ * u + M₀ * k) * v =
        ((H₁ + H₀) * u + M₀ * k) * v + M₁ * (k * u) := by ring

#print axioms affineProduct
#print axioms genericPacked
#print axioms constantPacked
#print axioms dirtyWordProduct
#print axioms leafDeterminant
#print axioms leafAnnihilates
#print axioms residualNonzero
#print axioms carrierFirst
#print axioms carrierSecond
#print axioms absorbLeftCoset
#print axioms finalGauge
#print axioms pivotCell
#print axioms nonpivotFrontier

end GVQCC.LoewnerFractionFree
