import Std
set_option autoImplicit false
namespace TowerInverseZero

def timesX (n poly a : Nat) : Nat :=
  if a.testBit (n-1) then Nat.xor (2*a) poly else 2*a
def multiply (n poly a b : Nat) : Nat → Nat
  | 0 => 0
  | k+1 => Nat.xor (if b % 2 = 1 then a else 0)
      (multiply n poly (timesX n poly a) (b/2) k)
def mul8 (a b : Nat) : Nat := multiply 3 11 a b 3
def mul64 (a b : Nat) : Nat := multiply 6 67 a b 6
def norm (a b : Nat) : Nat :=
  Nat.xor (Nat.xor (mul8 a a) (mul8 a b)) (mul8 5 (mul8 b b))
def embed (basis : List Nat) (x : Nat) : Nat :=
  (basis.zipIdx).foldl (fun v (b,i) => if x.testBit i then Nat.xor v b else v) 0
def embed8 := embed [1,14,23]
def embed64 := embed [1,14,23,34,21,19]
def inv8 (x : Nat) : Nat := ([0,1,5,6,7,2,3,4] : List Nat)[x]!
def towerInv (x : Nat) : Nat :=
  let a := x % 8
  let b := x / 8
  let k := inv8 (norm a b)
  embed64 (Nat.xor (mul8 (Nat.xor a b) k) (8*mul8 b k))
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem norm_zero : ∀ a b : Fin 8,
    norm a.val b.val = 0 ↔ a.val = 0 ∧ b.val = 0 := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem norm_conjugate : ∀ x : Fin 64,
    mul64 (embed64 x.val) (embed64 (Nat.xor x.val (x.val/8))) =
    embed8 (norm (x.val%8) (x.val/8)) := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem inverse_formula : ∀ x : Fin 64,
    (if x.val = 0 then towerInv x.val = 0
     else mul64 (embed64 x.val) (towerInv x.val) = 1) := by decide

theorem zero_pair (a b c : Bool) :
    ((!a && !b) && !c) = (!(a || b || c)) := by
  cases a <;> cases b <;> cases c <;> decide

theorem shared_pair (a b c t : Bool) :
    Bool.xor t ((a && b) && c) = Bool.xor t (a && b && c) := by
  cases a <;> cases b <;> cases c <;> cases t <;> decide

theorem dirty_fanout (a b p : Bool) :
    Bool.xor (Bool.xor b a) (Bool.xor a p) = Bool.xor b p := by
  cases a <;> cases b <;> cases p <;> decide

theorem phase_repay (a b m : Bool) :
    Bool.xor (m && (a && b)) ((m && a) && b) = false := by
  cases a <;> cases b <;> cases m <;> decide

theorem local_paid : (6 : Nat) + 3 + 12 + 1 = 22 := by decide
theorem local_width : (6 : Nat) + 7 + 3 + 3 = 19 := by decide
#print axioms norm_zero
#print axioms norm_conjugate
#print axioms inverse_formula
#print axioms zero_pair
#print axioms shared_pair
#print axioms dirty_fanout
#print axioms phase_repay
#print axioms local_paid
#print axioms local_width
end TowerInverseZero
