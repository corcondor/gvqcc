import Std

namespace ResidualBridge

-- Any nonzero term at a desired cyclic coefficient is the same ordinary
-- coefficient, whenever the degree bound rules out the first wrap.
theorem middle_window (short long wanted exponent : Nat)

    (hwlo : short ≤ wanted + 1)
    (hdeg : exponent + 2 ≤ short + long)
    (h : exponent % long = wanted) : exponent = wanted := by
  have hd := Nat.mod_add_div exponent long
  by_cases hq : exponent / long = 0
  · rw [h, hq, Nat.mul_zero, Nat.add_zero] at hd
    exact hd.symm
  · have hqpos : 1 ≤ exponent / long := Nat.pos_of_ne_zero hq
    have hm := Nat.mul_le_mul_left long hqpos
    rw [Nat.mul_one] at hm
    omega

-- Two sequences satisfying the same deterministic recurrence and agreeing
-- on its seed prefix agree everywhere. The abstract step includes monic
-- recurrence extension and any linear chart using the preceding words.
theorem recurrence_prefix_unique {α : Type} (d : Nat) (x y : Nat → α)
    (seed : ∀ i, i < d → x i = y i)
    (step : ∀ n, d ≤ n → (∀ j, j < n → x j = y j) → x n = y n) :
    ∀ i, x i = y i := by
  have agreeUpTo : ∀ n, ∀ i, i < n → x i = y i := by
    intro n
    induction n with
    | zero => intro i hi; omega
    | succ n ih =>
      intro i hi
      by_cases hn : i < n
      · exact ih i hn
      · have e : i = n := by omega
        subst i
        by_cases lt : n < d
        · exact seed n lt
        · exact step n (by omega) ih
  exact fun i => agreeUpTo (i + 1) i (by omega)

#print axioms middle_window
#print axioms recurrence_prefix_unique
end ResidualBridge
