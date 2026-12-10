import Lean
open Lean.Grind
set_option warningAsError true
namespace FusedQuotient
-- Index laws for t[j-i-1] in the upper triangular Toeplitz action.
theorem shiftedIndex (i j : Nat) :
    (j + 1) - (i + 1) - 1 = j - i - 1 := by omega
theorem quotientHeadIndex (j : Nat) :
    (j + 1) - 0 - 1 = j := by omega
-- The top monomial quotient is not altered by keeping the remainder live.
-- Polynomial or formal series elements may instantiate R; division itself
-- is not assumed to be a circuit operation.
theorem sharedOuter {R : Type} [Lean.Grind.CommRing R]
    (a b r v : R) (h : b * v = r) :
    b * (a + v) = a * b + r := by grind
theorem removeLeadingTwice {R : Type} [Lean.Grind.CommRing R]
    (hc : (1:R) + 1 = 0) (a b r : R) :
    (a * b + r) + a * b = r := by grind
theorem paidBudget :
    2 * 117747 + 45045 = 2 * 110439 + 45045 + 14616 := by decide
#print axioms shiftedIndex
#print axioms quotientHeadIndex
#print axioms sharedOuter
#print axioms removeLeadingTwice
#print axioms paidBudget
end FusedQuotient
