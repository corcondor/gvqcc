import Lean
namespace DeferredProjectiveEuclid
-- Field/ring laws isolated as hypotheses so this proof is generic and
-- independent of any representation or implementation of GF(4096).
theorem alignQuotient {R : Type} (add mul : R → R → R)
    (linear : R → R) (a g q h : R)
    (hdistrib : ∀ x y z, mul x (add y z) = add (mul x y) (mul x z))
    (hlinear : ∀ x y, linear (mul x y) = mul x (linear y))
    (hassoc : ∀ x y z, mul x (mul y z) = mul (mul x y) z) :
    mul a (add (mul g q) (linear (mul g h))) =
      mul (mul a g) (add q (linear h)) := by
  rw [hlinear, ← hdistrib, hassoc]

theorem normalizedCongruence {R : Type} (mul : R → R → R)
    (a g y f : R)
    (hassoc : ∀ x y z, mul x (mul y z) = mul (mul x y) z)
    (hchild : y = mul g f) :
    mul a y = mul (mul a g) f := by
  rw [hchild, hassoc]

theorem dirtyScaleCancel (old new coin : Bool)
    (h : old = new) :
    Bool.xor (old && coin) (new && coin) = false := by
  subst old
  cases new <;> cases coin <;> decide

theorem profileBudget :
    578 * 42 + 66 * 66 = 354 * 42 + 98 * 66 + 7296 := by decide

theorem stageBudget : 127836 * 2 + 45045 = 120540 * 2 + 45045 + 14592 := by decide

#print axioms alignQuotient
#print axioms normalizedCongruence
#print axioms dirtyScaleCancel
#print axioms profileBudget
#print axioms stageBudget
end DeferredProjectiveEuclid
