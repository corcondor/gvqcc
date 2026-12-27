import Lean
namespace SingularCRT
theorem singularEntry {F : Type} (add mul : F → F → F) (zero : F)
    (hzr : ∀ a, mul a zero = zero) (hzl : ∀ a, mul zero a = zero)
    (haz : ∀ a, add a zero = a) (a b c d : F) :
    add (mul a c) (mul (mul b zero) d) = mul a c := by
  simp only [hzr, hzl, haz]
theorem crossTerm {F : Type} (add mul : F → F → F)
    (hl : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c))
    (hr : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (hc : ∀ p q r s,
      add (add (add p q) (add r s)) (add p s) = add q r)
    (a b c d : F) :
    add (mul (add a b) (add c d)) (add (mul a c) (mul b d)) =
      add (mul a d) (mul b c) := by
  rw [hl, hr, hr]
  exact hc _ _ _ _
theorem reconstruct {P V : Type} (observe : P → V)
    (inj : ∀ x y, observe x = observe y → x = y)
    (x y : P) (h : observe x = observe y) : x = y := inj x y h
theorem paidCount : (6*7 + 6 + 4*3 + 2 : Nat) * 42 = 2604 := by decide
theorem improvement : (63 : Nat)*42 - 2604 = 42 := by decide
#print axioms singularEntry
#print axioms crossTerm
#print axioms reconstruct
#print axioms paidCount
#print axioms improvement
end SingularCRT
