import Std
set_option autoImplicit false
namespace QV2Exact889
def bx (x y : Bool) : Bool := Bool.xor x y
def bit (x : Bool) : Nat := if x then 1 else 0
def parity : List Bool → Bool
  | [] => false
  | x :: xs => bx x (parity xs)
def paid : List Bool → Nat
  | [] => 0
  | x :: xs => bit x + paid xs

theorem phase_batch (g h a b c : Bool) :
    bx (g && a && b && c) (h && a && b && c) =
      (bx g h && a && b && c) := by
  cases g <;> cases h <;> cases a <;> cases b <;> cases c <;> decide

theorem batch_cost (g h : Bool) :
    bit g + bit h = bit (bx g h) + 2 * bit (g && h) := by
  cases g <;> cases h <;> decide

theorem parity_phase (gs : List Bool) (p : Bool) :
    parity (gs.map (fun g => g && p)) = (parity gs && p) := by
  induction gs with
  | nil => cases p <;> decide
  | cons g gs ih =>
    simp only [List.map_cons, parity, ih]
    cases g <;> cases p <;> cases parity gs <;> decide

theorem parity_budget (gs : List Bool) : bit (parity gs) ≤ paid gs := by
  induction gs with
  | nil => decide
  | cons g gs ih =>
    cases g <;> cases h : parity gs <;> simp_all [parity, paid, bit, bx] <;> omega

-- A measured bit is a copy of a live coordinate, and the following
-- phase repayment has precisely the same predicate. The classical
-- outcome must be dead after this repayment (external side condition).
theorem copy_erase (v duplicate m repayment : Bool)
    (hd : duplicate = v) (hp : repayment = v) :
    (false, bx (m && v) (m && repayment)) = (bx v duplicate, false) := by
  subst duplicate
  subst repayment
  cases v <;> cases m <;> decide

theorem product_copy_erase (a b duplicate m : Bool)
    (hd : duplicate = (a && b)) :
    (false, bx (m && (a && b)) (m && a && b)) =
      (bx (a && b) duplicate, false) := by
  subst duplicate
  cases a <;> cases b <;> cases m <;> decide

theorem complementary_product (a b : Bool) :
    ((!a) && b) = bx b (a && b) := by
  cases a <;> cases b <;> decide

theorem joint_complement (a b : Bool) :
    ((!a) && (!b)) = bx (bx (bx true a) b) (a && b) := by
  cases a <;> cases b <;> decide

theorem affine_phase_zero (a b : Bool) : (a && b && bx a b) = false := by
  cases a <;> cases b <;> decide

theorem affine_phase_one (a b : Bool) : (a && b && !(bx a b)) = (a && b) := by
  cases a <;> cases b <;> decide

theorem accounting : (333684 : Nat) = 333683 + 1 ∧ (65337 : Nat) = 65312 + 25 := by decide

#print axioms phase_batch
#print axioms batch_cost
#print axioms parity_phase
#print axioms parity_budget
#print axioms copy_erase
#print axioms product_copy_erase
#print axioms complementary_product
#print axioms joint_complement
#print axioms affine_phase_zero
#print axioms affine_phase_one
#print axioms accounting
end QV2Exact889
