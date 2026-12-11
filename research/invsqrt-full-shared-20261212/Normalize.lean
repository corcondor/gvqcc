/-! Boolean and index bounds used by the deterministic normalization circuit. -/

namespace InvSqrt

def extent (j : Fin 4) : Nat := 2 ^ j.val

def priorBound (j : Fin 4) : Nat := min (extent j - 1) (10 - extent j)

/-- When a binary shift is active, the earlier shift fits its scheduled source
    range, and every borrowed pad touched by this step is initially zero. -/
theorem shiftPadding : ∀ (s : Fin 11) (j : Fin 4),
    (s.val / extent j) % 2 = 1 →
      s.val % extent j ≤ priorBound j ∧
      extent j + priorBound j ≤ 10 ∧ extent j + priorBound j ≤ 2 * s.val := by
  decide

/-- Fetching into a dirty bank and XORing both selected values removes the
    unknown bit, even when the destination itself holds an unknown bit. -/
theorem borrowedWord (value dirty target : Bool) :
    xor (xor target dirty) (xor dirty value) = xor target value := by
  cases value <;> cases dirty <;> cases target <;> decide

end InvSqrt
