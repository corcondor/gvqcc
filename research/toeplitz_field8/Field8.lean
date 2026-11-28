import Std

namespace ToeplitzField8

theorem evaluation_shear_involutive (a v : Bool) :
    ((a ^^ v) ^^ v) = a := by
  cases a <;> cases v <;> rfl

theorem measured_product_debt (a b m : Bool) :
    ((m && (a && b)) ^^ ((a && b) && m)) = false := by
  cases a <;> cases b <;> cases m <;> rfl

def dot : List (Bool × Bool) → Bool
  | [] => false
  | (m,w)::xs => (m && w) ^^ dot xs

def projectedDot (p : Bool) : List (Bool × Bool) → Bool
  | [] => false
  | (m,w)::xs => (m && (w && p)) ^^ projectedDot p xs

/-- A measured projected product may be repaid using the classical transpose. -/
theorem transpose_debt (xs : List (Bool × Bool)) (p : Bool) :
    projectedDot p xs = (dot xs && p) := by
  induction xs with
  | nil => cases p <;> rfl
  | cons x xs ih =>
    obtain ⟨m,w⟩ := x
    change ((m && (w && p)) ^^ projectedDot p xs) = (((m && w) ^^ dot xs) && p)
    rw [ih]
    cases m <;> cases w <;> cases p <;> cases dot xs <;> rfl

theorem eight_point_count :
    (32 : Nat)^8 * 2^56 = 4096^8 := by decide

/-- Equality of the conservative denominators: swap the evaluation and hash exponents. -/
theorem swapped_bound_numerator :
    (1 : Nat) + 2^(56-54) = 5 := by decide

theorem cost_888 :
    8 * 2 * 42 + (54 - 10) + (10 - 2) + (54 - 2 * 10) = (758 : Nat) := by decide

theorem cost_900 :
    8 * 2 * 42 + (54 - 16) + (16 - 2) + (54 - 2 * 16) = (746 : Nat) := by decide

theorem width_888 : 816 + 54 + 10 + 8 = (888 : Nat) := by decide

theorem width_900 : 816 + 54 + 16 + 14 = (900 : Nat) := by decide

#print axioms evaluation_shear_involutive
#print axioms measured_product_debt
#print axioms transpose_debt
#print axioms eight_point_count
#print axioms swapped_bound_numerator
#print axioms cost_888
#print axioms cost_900
#print axioms width_888
#print axioms width_900
end ToeplitzField8
