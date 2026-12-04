import Std
set_option autoImplicit false
namespace DirectRank

def bit (a : Bool) : Nat := if a then 1 else 0
def full (x y z : Bool) : Bool × Bool :=
  let p := Bool.xor x y
  let q := Bool.xor y z
  let r := q && !p
  (Bool.xor p z, Bool.xor r z)

theorem full_weight (x y z : Bool) :
    bit (full x y z).1 + 2 * bit (full x y z).2 =
    bit x + bit y + bit z := by
  cases x <;> cases y <;> cases z <;> decide

def half (x y : Bool) : Bool × Bool := (Bool.xor x y, y && !(Bool.xor x y))
theorem half_weight (x y : Bool) :
    bit (half x y).1 + 2 * bit (half x y).2 = bit x + bit y := by
  cases x <;> cases y <;> decide

theorem bucket_split (p y : Bool) :
    bit (p && !y) + bit (p && y) = bit p := by
  cases p <;> cases y <;> decide

theorem split_emitter (p y : Bool) :
    Bool.xor p (p && !y) = (p && y) := by
  cases p <;> cases y <;> decide

def cap (n : Nat) : Nat := min n 15
theorem cap_succ (n : Nat) : cap (cap n + 1) = cap (n + 1) := by
  unfold cap
  omega

def zeroBonus (n : Nat) : Nat := if n = 0 then 0 else min (n+1) 15
theorem zeroBonus_cap (n : Nat) :
    zeroBonus (cap n) = zeroBonus n := by
  unfold cap zeroBonus
  split <;> split <;> omega

def best : List Nat → Nat
  | [] => 0
  | a :: l => max a (best l)

theorem best_le (l : List Nat) (b : Nat) (h : ∀ x, x ∈ l → x ≤ b) :
    best l ≤ b := by
  induction l with
  | nil => exact Nat.zero_le b
  | cons a l ih =>
    simp only [best]
    have ha : a ≤ b := h a (by simp)
    have hl : best l ≤ b := ih (fun x hx => h x (by simp [hx]))
    omega

-- The reflected mask transform is independent of the fixed shift k.
-- This lemma concerns only the modular index, not the field-matrix coefficients.
theorem shift_reflect (j k : Nat) :
    (((4095 - j) % 4095) + k) % 4095 =
    ((4095 - j) + k) % 4095 := by
  omega

theorem budget : (494958838 : Nat) < 499000000 := by decide
theorem reduction : (1072772507 - 494958838 : Nat) = 577813669 := by decide

#print axioms full_weight
#print axioms half_weight
#print axioms bucket_split
#print axioms split_emitter
#print axioms cap_succ
#print axioms zeroBonus_cap
#print axioms best_le
#print axioms shift_reflect
#print axioms budget
#print axioms reduction
end DirectRank
