import Std
namespace CausalPhaseCode

def bit (x : Bool) : Nat := if x then 1 else 0
def xor3 (x y z : Bool) : Bool := Bool.xor (Bool.xor x y) z
def eval3 (a b c x y z : Bool) : Bool :=
  xor3 (a && x) (b && y) (c && z)
def weight3 (a b c : Bool) (u v w : Nat) : Nat :=
  bit a * u + bit b * v + bit c * w

theorem kernel_flip3 (a b c x y z : Bool)
    (h : xor3 x y z = false) :
    eval3 (!a) (!b) (!c) x y z = eval3 a b c x y z := by
  cases a <;> cases b <;> cases c <;> cases x <;> cases y <;> cases z <;>
    simp_all [eval3, xor3]

theorem complement_weight (a b c : Bool) (u v w : Nat) :
    weight3 a b c u v w + weight3 (!a) (!b) (!c) u v w = u + v + w := by
  cases a <;> cases b <;> cases c <;> simp [weight3, bit, Nat.add_assoc, Nat.add_comm, Nat.add_left_comm]

def select3 (a b c : Bool) (u v w : Nat) : Bool :=
  decide (weight3 (!a) (!b) (!c) u v w < weight3 a b c u v w)

theorem select3_cost (a b c : Bool) (u v w : Nat) :
    (if select3 a b c u v w then weight3 (!a) (!b) (!c) u v w
     else weight3 a b c u v w) ≤ weight3 a b c u v w := by
  unfold select3
  split <;> simp_all
  omega

theorem xor_complement_pair (a b f : Bool) :
    Bool.xor (a && f) (b && f) = (Bool.xor a b && f) := by
  cases a <;> cases b <;> cases f <;> rfl

theorem majority3_unit_sum :
  (([false,true].flatMap fun a =>
    [false,true].flatMap fun b =>
    [false,true].map fun c => weight3 a b c 1 1 1).foldl (· + ·) 0) = 12 := by decide

theorem majority3_unit_min_sum :
  (([false,true].flatMap fun a =>
    [false,true].flatMap fun b =>
    [false,true].map fun c =>
      min (weight3 a b c 1 1 1) (weight3 (!a) (!b) (!c) 1 1 1)).foldl (· + ·) 0) = 6 := by decide

#print axioms kernel_flip3
#print axioms complement_weight
#print axioms select3_cost
#print axioms xor_complement_pair
#print axioms majority3_unit_sum
#print axioms majority3_unit_min_sum
end CausalPhaseCode
