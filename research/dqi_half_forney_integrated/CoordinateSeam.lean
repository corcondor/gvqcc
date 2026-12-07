import Std
namespace CoordinateSeam
-- Conditional ring identity on any truncated coefficient-series algebra.
theorem seam {R : Type} (add mul : R → R → R)
    (X a b g h G H t : R)
    (assoc : ∀ u v w, mul (mul u v) w = mul u (mul v w))
    (hg : mul b g = G) (hh : mul b h = H) (ht : mul t b = a) :
    add (mul b g) (mul a h) = add G (mul t H) ∧
    add (mul b h) (mul X (mul a g)) = add H (mul X (mul t G)) ∧
    mul a g = mul t G := by
  have ag : mul a g = mul t G := by rw [← ht, assoc, hg]
  have ah : mul a h = mul t H := by rw [← ht, assoc, hh]
  exact ⟨by rw [hg, ah], by rw [hh, ag], ag⟩

theorem budgetFormula (m S k r : Int) :
    (2*m+4*S-(2*m+2*(m+S-k)+r))*42 +
    ((4*r+2)-(6*r+2))*66 = 84*(S-m+k)-174*r := by omega

theorem bridgeBudget : 237*42 + 3486 = (212+108)*42 := by decide
theorem combinedBudget : 286125 + 2*3486 = 293097 := by decide
theorem sparseLoss : (46*42+10*66)+1440 = 74*42+14*66 := by decide
#print axioms seam
#print axioms budgetFormula
#print axioms bridgeBudget
#print axioms combinedBudget
#print axioms sparseLoss
end CoordinateSeam
