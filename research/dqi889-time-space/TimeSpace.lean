import Std

set_option autoImplicit false

namespace DqiTimeSpace

def mcxPaid (k : Nat) : Nat :=
  if k < 2 then 0 else if k = 2 then 1 else 4*k-8

def rangeFrom (lo hi : Nat) : List Nat :=
  (List.range (hi-lo)).map (lo + ·)

def uncachedBetween (b p q : Nat) : Nat :=
  ((rangeFrom (p+1) q).map fun j => 2 * mcxPaid ((if p=0 then 0 else 1) + b*(j-p))).sum

def checkpointCost (b n : Nat) (start : Nat) : List Nat → Nat
  | [] => uncachedBetween b start (n+1)
  | q :: qs =>
      uncachedBetween b start q +
      2 * mcxPaid ((if start=0 then 0 else 1) + b*(q-start)) +
      checkpointCost b n q qs

theorem recorded_35_costs :
    checkpointCost 12 35 0 [] = 59920 ∧
    checkpointCost 12 35 0 [4,7,11,15,19,23,27,31] = 7944 ∧
    checkpointCost 12 35 0 [3,5,7,9,11,13,15,17,19,21,23,25,27,29,31,33] = 4880 := by
  decide

theorem core_width (m : Nat) (hm : m ≤ 16) : 2*35*12 + (6+3+2*12) + m ≤ 889 := by
  omega

theorem record_capacity (d w : Nat) : 2*(d+w) = 2*d + 2*w := by omega

theorem record_coefficients (d : Nat) (hd : 0 < d) : d + 1 + (d-1) = 2*d := by omega

theorem surviving_prefix_tests {α : Type} (zero : α) (x y : Nat → α) (g : Nat)
    (x_before : ∀ i, i < g → x i = zero)
    (y_before : ∀ i, i < g → y i = zero)
    (x_pivot : x g ≠ zero) (y_pivot : y g = x g) (j : Nat) :
    (∀ i, i < j → x i = zero) ↔ (∀ i, i < j → y i = zero) := by
  constructor
  · intro h i hi
    by_cases hgap : i < g
    · exact y_before i hgap
    · exact False.elim (x_pivot (h g (by omega)))
  · intro h i hi
    by_cases hgap : i < g
    · exact x_before i hgap
    · exact False.elim (x_pivot (y_pivot.symm.trans (h g (by omega))))

theorem guarded_dirty_loan (g d z target : Bool) :
    (Bool.xor (Bool.xor target (g && d)) (g && Bool.xor d z),
       Bool.xor (Bool.xor d z) z) =
    (Bool.xor target (g && z), d) := by
  cases g <;> cases d <;> cases z <;> cases target <;> decide

theorem dirty_hmr_loses_value (z : Bool) :
    (fun (_ : Bool) => false) (Bool.xor false z) =
    (fun (_ : Bool) => false) (Bool.xor true z) := by rfl

theorem ccz_debt (m a b c : Bool) :
    Bool.xor (m && ((a && b) && c)) ((m && c) && (a && b)) = false := by
  cases m <;> cases a <;> cases b <;> cases c <;> decide

theorem hmr_mask_contraction (m n a b : Bool) :
    Bool.xor (m && (a && b)) (n && (a && b)) =
    (Bool.xor m n && a && b) := by
  cases m <;> cases n <;> cases a <;> cases b <;> decide

theorem phase_cancellation (p m v : Bool) :
    Bool.xor (Bool.xor p (m && v)) (m && v) = p := by
  cases p <;> cases m <;> cases v <;> decide

theorem merge_split (l j h : Nat) :
    l ≤ max j h ↔ (l ≤ j) ∨ (j < l ∧ l ≤ h) := by
  omega

theorem merge_is_disjoint (l m t p : Nat)
    (ht : t < l ∨ m ≤ t) (hp : l ≤ p ∧ p < m) : t ≠ p := by
  omega

def fermatFactors : Nat → Nat
  | 0 => 1
  | k+1 => fermatFactors k * (1 + 2^(2^k))

theorem fermatFactors_succ (k : Nat) : fermatFactors k + 1 = 2^(2^k) := by
  induction k with
  | zero => decide
  | succ k ih =>
    simp only [fermatFactors, Nat.pow_succ 2 k, Nat.mul_two, Nat.pow_add]
    rw [← ih]
    simp [Nat.mul_add, Nat.add_mul, Nat.add_assoc, Nat.add_left_comm, Nat.add_comm]
    omega

def balancedCost (base merge : Nat) : Nat → Nat
  | 0 => base
  | h+1 => 2 * balancedCost base merge h + merge * 2^(h+1)

theorem balanced_cost_closed (base merge depth : Nat) :
    balancedCost base merge depth = (base + merge * depth) * 2^depth := by
  induction depth with
  | zero => simp [balancedCost]
  | succ depth ih =>
    rw [balancedCost, ih, Nat.mul_succ merge depth]
    simp [Nat.pow_succ, Nat.mul_add, Nat.add_mul, Nat.mul_assoc, Nat.mul_left_comm,
      Nat.mul_comm, Nat.add_assoc]

theorem locator_budget (extract suffix goal : Nat) (h : 2*extract+suffix < goal) :
    extract ≤ (goal - suffix - 1) / 2 := by omega

#print axioms recorded_35_costs
#print axioms core_width
#print axioms record_capacity
#print axioms record_coefficients
#print axioms surviving_prefix_tests
#print axioms guarded_dirty_loan
#print axioms dirty_hmr_loses_value
#print axioms ccz_debt
#print axioms hmr_mask_contraction
#print axioms phase_cancellation
#print axioms merge_split
#print axioms merge_is_disjoint
#print axioms fermatFactors_succ
#print axioms balanced_cost_closed
#print axioms locator_budget

end DqiTimeSpace
