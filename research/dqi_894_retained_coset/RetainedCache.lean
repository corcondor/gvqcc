import Lean
set_option autoImplicit false
namespace RetainedCache
def bx (a b : Bool) : Bool := Bool.xor a b

-- Measurement phase of a degree-two term and its conditional CZ repayment.
theorem quadratic_repay (a b m phase : Bool) :
    bx (bx phase (m && a && b)) (m && a && b) = phase := by
  cases a <;> cases b <;> cases m <;> cases phase <;> decide

theorem linear_repay (a m phase : Bool) :
    bx (bx phase (m && a)) (m && a) = phase := by
  cases a <;> cases m <;> cases phase <;> decide

theorem xor_product (a b c : Bool) :
    (a && bx b c) = bx (a && b) (a && c) := by
  cases a <;> cases b <;> cases c <;> decide

-- A retained value is valid at retirement if its source is restored.
theorem retained_value {A B : Type} (f : A → B) (s s' : A) (r : B)
    (h : r = f s) (hs : s' = s) : r = f s' := by
  rw [hs]
  exact h

-- HMR debts cancel coefficientwise; the theorem is for arbitrary outcomes.
theorem four_debts (a b c d m n p q phase : Bool) :
    bx (bx (bx (bx (bx (bx (bx (bx phase (a && m)) (b && n))
      (c && p)) (d && q)) (d && q)) (c && p)) (b && n)) (a && m) = phase := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases m <;> cases n <;>
    cases p <;> cases q <;> cases phase <;> decide

theorem cache_cost : (102 : Nat) - 66 = 36 := by decide
theorem work_width : (12 : Nat) + 18 + 12 = 42 := by decide
theorem full_width : (840 : Nat) + 42 + 12 = 894 := by decide
theorem scan_width : (840 : Nat) + 10 + 44 = 894 := by decide
theorem profile34_cost : (254949 : Nat) - 36 * (2 * 87 + 2 * 1) = 248613 := by decide
theorem profile33_cost : (259473 : Nat) - 36 * (2 * 87 + 2 * 3) = 252993 := by decide
theorem profile30_cost : (275133 : Nat) - 36 * (2 * 87 + 2 * 9) = 268221 := by decide
theorem profile26_cost : (306753 : Nat) - 36 * (2 * 87 + 2 * 17) = 299265 := by decide

#print axioms quadratic_repay
#print axioms linear_repay
#print axioms xor_product
#print axioms retained_value
#print axioms four_debts
#print axioms cache_cost
#print axioms work_width
#print axioms full_width
#print axioms scan_width
#print axioms profile34_cost
#print axioms profile33_cost
#print axioms profile30_cost
#print axioms profile26_cost
end RetainedCache
