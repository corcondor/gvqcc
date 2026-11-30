import Std
namespace MovingTag
def bx (a b : Bool) : Bool := !(a == b)
theorem packed_pair (l₁ l₂ h₁ h₂ : Bool) :
    bx (bx (bx l₁ h₂ && bx l₂ h₁) (l₁ && l₂)) (h₁ && h₂)
      = bx (l₁ && h₁) (l₂ && h₂) := by
  cases l₁ <;> cases l₂ <;> cases h₁ <;> cases h₂ <;> decide
theorem masked_involution (a q t : Bool) :
    bx (bx t (a && q)) (a && q) = t := by
  cases a <;> cases q <;> cases t <;> decide
theorem masked_identity (a q t : Bool) (h : (a && q) = false) :
    bx t (a && q) = t := by
  rw [h]
  cases t <;> decide
theorem phase_distribution (m a b : Bool) :
    (m && bx a b) = bx (m && a) (m && b) := by
  cases m <;> cases a <;> cases b <;> decide
theorem phase_repayment (m q : Bool) :
    bx (m && q) (m && q) = false := by
  cases m <;> cases q <;> decide
theorem four_copies_cost : 3262 + 4 * (8+1) = (3298 : Nat) := by decide
#print axioms packed_pair
#print axioms masked_involution
#print axioms masked_identity
#print axioms phase_distribution
#print axioms phase_repayment
#print axioms four_copies_cost
end MovingTag
