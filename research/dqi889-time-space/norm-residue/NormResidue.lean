import Std

set_option autoImplicit false
set_option maxRecDepth 4096

namespace DqiNormResidue

theorem top_coefficient_unique (d s i j : Nat)
    (positive : d > 0) (factorDegree : i ≤ s) (remainderDegree : j < d)
    (target : i + j = d + s - 1) : i = s ∧ j = d - 1 := by
  omega

def shift {F : Type} [OfNat F 0] (coeff : Nat → F) (s i : Nat) : F :=
  if s ≤ i then coeff (i - s) else 0

theorem monomial_padding_top {F : Type} [OfNat F 0]
    (coeff : Nat → F) (d s : Nat) (positive : d > 0) :
    shift coeff s (d + s - 1) = coeff (d - 1) := by
  have le : s ≤ d + s - 1 := by omega
  have index : d + s - 1 - s = d - 1 := by omega
  simp [shift, le, index]

theorem factor_coordinates : 63 * 65 = 4095 ∧ ((65 + 63) * 32) % 4095 = 1 := by
  decide

theorem carry_phase_debt (old carry coin : Bool) :
    ((carry && old) && coin) ^^
      (coin && carry && !(old ^^ carry)) = false := by
  cases old <;> cases carry <;> cases coin <;> decide

def admit35 (n : Nat) : Bool :=
  ((!n.testBit 6) && (!n.testBit 5)) ^^
  ((!n.testBit 6) && n.testBit 5 && (!n.testBit 4) && (!n.testBit 3) && (!n.testBit 2))

theorem weight_comparator : ∀ n : Fin 128, admit35 n.val = decide (n.val ≤ 35) := by
  decide

theorem measured_costs :
    2 * 1240 + 62 = 2542 ∧
    63 * (2 * 65 * (11 + 6) + 2 * 5 * 11 + 4 + 2 * (2 + 5)) = 147294 := by
  decide

end DqiNormResidue

#print axioms DqiNormResidue.top_coefficient_unique
#print axioms DqiNormResidue.monomial_padding_top
#print axioms DqiNormResidue.factor_coordinates
#print axioms DqiNormResidue.carry_phase_debt
#print axioms DqiNormResidue.weight_comparator
#print axioms DqiNormResidue.measured_costs
