import Std
set_option autoImplicit false
namespace GuardedIntegration
def bx (a b : Bool) : Bool := Bool.xor a b

theorem guarded_phase (m a b c : Bool) :
    (if m then a && b && c else false) = (m && a && b && c) := by
  cases m <;> cases a <;> cases b <;> cases c <;> decide

theorem inner_repayment (m h a b : Bool) :
    bx (m && h && (a && b)) (m && (h && a) && b) = false := by
  cases m <;> cases h <;> cases a <;> cases b <;> decide

theorem gated_product (root a b : Bool) :
    ((root && a) && b) = (root && (a && b)) := by
  cases root <;> cases a <;> cases b <;> decide

theorem threshold_mask (on lt d : Bool) :
    (d && bx on (on && lt)) = (d && on && !lt) := by
  cases on <;> cases lt <;> cases d <;> decide

-- Forward triangular cross updates have disjoint left read and right write ranges.
theorem split_read_write (i j mid : Nat) (hi : i < mid) (hj : mid ≤ j) :
    i < j := by omega
theorem triangular_partition (i j mid : Nat) (_h : i < j) :
    (j < mid) ∨ (i < mid ∧ mid ≤ j) ∨ (mid ≤ i) := by omega

-- XOR shears are inverted by applying the same update, keeping the read side unchanged.
theorem shear_inverse (x u : Bool) : bx (bx x u) u = x := by
  cases x <;> cases u <;> decide

-- Static accounting of the assembled V17 physical tape.
theorem static_accounting : (2911222 : Nat) = 1291811 + 327600 + 1291811 := by decide
theorem measured_budget : (11228281992 : Nat) = 10319445826 + 908836166 := by decide

#print axioms guarded_phase
#print axioms inner_repayment
#print axioms gated_product
#print axioms threshold_mask
#print axioms split_read_write
#print axioms triangular_partition
#print axioms shear_inverse
#print axioms static_accounting
#print axioms measured_budget
end GuardedIntegration
