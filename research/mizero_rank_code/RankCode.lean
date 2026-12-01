import Std
set_option autoImplicit false
namespace RankCodeSwitch

def bit (b : Bool) : Nat := if b then 1 else 0
def dist (a b : Bool) : Nat := bit (Bool.xor a b)

theorem col3 (a b c : Bool) :
    dist a b + dist a c + dist b c ≤ 2 := by
  cases a <;> cases b <;> cases c <;> decide

theorem col4 (a b c d : Bool) :
    dist a b + dist a c + dist a d + dist b c + dist b d + dist c d ≤ 4 := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem col5 (a b c d e : Bool) :
    dist a b + dist a c + dist a d + dist a e + dist b c +
    dist b d + dist b e + dist c d + dist c e + dist d e ≤ 6 := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> decide

def total : List Nat → Nat
  | [] => 0
  | x :: xs => x + total xs

theorem column_sum (k : Nat) (xs : List Nat) (h : ∀ x ∈ xs, x ≤ k) :
    total xs ≤ xs.length * k := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    have hx : x ≤ k := h x (by simp)
    have ht : ∀ y ∈ xs, y ≤ k := by
      intro y hy
      exact h y (by simp [hy])
    have hh := ih ht
    simp only [total, List.length_cons, Nat.add_mul]
    omega

theorem tail_four_modes (n : Nat) (h : 32 ≤ 4*n) : 8 ≤ n := by omega
theorem tail_three_modes (n : Nat) (h : 12 ≤ 2*n) : 6 ≤ n := by omega
theorem tail_five_modes (n : Nat) (h : 80 ≤ 6*n) : 14 ≤ n := by omega
theorem joint_all_full_support (n : Nat) (h : 784 ≤ 30*n) : 27 ≤ n := by omega

theorem shear_inverse (v l d : Bool) :
    Bool.xor (Bool.xor v (l && d)) (l && d) = v := by
  cases v <;> cases l <;> cases d <;> rfl

#print axioms col3
#print axioms col4
#print axioms col5
#print axioms column_sum
#print axioms tail_four_modes
#print axioms tail_three_modes
#print axioms tail_five_modes
#print axioms joint_all_full_support
#print axioms shear_inverse
end RankCodeSwitch
