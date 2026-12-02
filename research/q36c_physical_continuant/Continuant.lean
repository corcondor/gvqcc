import Std

namespace PhysicalContinuant

section Generic
variable {R : Type}
variable (add mul : R → R → R)

theorem shuffle
    (aa : ∀ a b c, add (add a b) c = add a (add b c))
    (ac : ∀ a b, add a b = add b a)
    (a b c d : R) :
    add (add a b) (add c d) = add (add a c) (add b d) := by
  calc
    add (add a b) (add c d) = add a (add b (add c d)) := aa a b (add c d)
    _ = add a (add (add b c) d) := congrArg (add a) (aa b c d).symm
    _ = add a (add (add c b) d) := by rw [ac b c]
    _ = add a (add c (add b d)) := congrArg (add a) (aa c b d)
    _ = add (add a c) (add b d) := (aa a c (add b d)).symm

/-- One row of transfer-matrix composition with the public initial W
factored out of the second column. Applies to a commutative semiring,
including polynomials over GF(4096), on supplying its laws. -/
theorem normalized_transfer
    (aa : ∀ a b c, add (add a b) c = add a (add b c))
    (ac : ∀ a b, add a b = add b a)
    (ma : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (mc : ∀ a b, mul a b = mul b a)
    (ld : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (rd : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c))
    (z v a b c d w p q : R) :
    add (mul z (add (mul a p) (mul w (mul b q))))
        (mul v (add (mul c p) (mul w (mul d q)))) =
    add (mul (add (mul z a) (mul v c)) p)
        (mul w (mul (add (mul z b) (mul v d)) q)) := by
  simp only [ld, rd, ← ma]
  rw [mc z w, mc v w]
  exact shuffle add aa ac _ _ _ _

end Generic

/-- Cost for the eleven-step value-only model; does not price reversible erasure. -/
theorem sequential_cost : 319 * 42 = (13398 : Nat) := by decide
theorem blocked_cost : (138 + 130) * 42 = (11256 : Nat) := by decide
theorem model_saving : (319 - (138 + 130)) * 42 = (2142 : Nat) := by decide

/-- The naive full four-polynomial matrix stores 44 field words. -/
theorem explicit_matrix_storage : (12 + 11 + 11 + 10) * 12 = (528 : Nat) := by decide
theorem insufficient_known_zero_bits : (528 - 22 * 12 : Nat) > 47 := by decide

#print axioms normalized_transfer
#print axioms model_saving
#print axioms insufficient_known_zero_bits
end PhysicalContinuant
