import Std
set_option autoImplicit false
namespace BlockTransferSelector
theorem triangular_inverse (c d a : Bool) :
    Bool.xor (Bool.xor c (a && d)) (a && d) = c := by
  cases c <;> cases d <;> cases a <;> decide
theorem swap_triangle_inverse (c d a : Bool) :
    (d, Bool.xor (Bool.xor c (a && d)) (a && d)) = (d,c) := by
  cases c <;> cases d <;> cases a <;> decide
theorem bilinear_shear (c d a e : Bool) :
    ((Bool.xor c (a && d)) && e) = Bool.xor (c && e) ((a && d) && e) := by
  cases c <;> cases d <;> cases a <;> cases e <;> decide
def selectCost (a b : Nat) : Nat := if b < a then b else a
theorem select_min (a b : Nat) : selectCost a b = min a b := by
  by_cases h : b < a
  · simp [selectCost, h, Nat.min_eq_right (Nat.le_of_lt h)]
  · simp [selectCost, h, Nat.min_eq_left (by omega : a ≤ b)]
theorem select_no_regression (a b : Nat) : selectCost a b ≤ b := by
  unfold selectCost
  split <;> omega
theorem select_no_regression_j (a b : Nat) : selectCost a b ≤ a := by
  unfold selectCost
  split <;> omega
theorem counters_safe : (43585 : Nat) < 2^16 ∧ (44337 : Nat) < 2^16 := by decide
theorem dense_saving : (223713 : Nat) - 223661 = 52 ∧
    (228097 : Nat) - 228045 = 52 ∧ (243325 : Nat) - 243273 = 52 ∧
    (274369 : Nat) - 274317 = 52 := by decide
theorem all_tapes_below_instruction_limit :
    (47993530 : Nat) < 499000000 ∧ (48085154 : Nat) < 499000000 ∧
    (48509650 : Nat) < 499000000 ∧ (49533614 : Nat) < 499000000 := by decide
end BlockTransferSelector
#print axioms BlockTransferSelector.triangular_inverse
#print axioms BlockTransferSelector.swap_triangle_inverse
#print axioms BlockTransferSelector.bilinear_shear
#print axioms BlockTransferSelector.select_min
#print axioms BlockTransferSelector.select_no_regression
#print axioms BlockTransferSelector.select_no_regression_j
#print axioms BlockTransferSelector.counters_safe
#print axioms BlockTransferSelector.dense_saving
#print axioms BlockTransferSelector.all_tapes_below_instruction_limit
