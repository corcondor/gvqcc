namespace PaidOnly
def bitSum : List Bool → Bool
  | [] => false
  | x :: xs => Bool.xor x (bitSum xs)

theorem clean_and_true (a b : Bool) (h : (a && b) = true) :
    a = true ∧ b = true := by
  cases a <;> cases b <;> simp_all

theorem control_zero (g x : Bool) (h : g = false) : (g && x) = false := by
  subst g
  rfl

theorem control_one (g x : Bool) (h : g = true) : (g && x) = x := by
  subst g
  cases x <;> rfl

theorem common_factor (a b c : Bool) :
    (a && Bool.xor b c) = Bool.xor (a && b) (a && c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem plane_change (a b : Bool) :
    (a && Bool.xor a b) = Bool.xor a (a && b) := by
  cases a <;> cases b <;> decide

theorem sum_factor (a : Bool) (xs : List Bool) :
    bitSum (xs.map (fun x => a && x)) = (a && bitSum xs) := by
  induction xs with
  | nil => cases a <;> rfl
  | cons x xs ih =>
    simp only [List.map_cons, bitSum, ih]
    exact (common_factor a x (bitSum xs)).symm

theorem complement_product (a : Bool) : (a && !a) = false := by
  cases a <;> decide

theorem paid_count : (311032 : Nat) + 6818 + 108 = 317958 := by decide

#print axioms clean_and_true
#print axioms control_zero
#print axioms control_one
#print axioms common_factor
#print axioms plane_change
#print axioms sum_factor
#print axioms complement_product
#print axioms paid_count
end PaidOnly
