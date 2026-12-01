import Lean
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace BlockedLaurent
def blocks : List (Nat × Nat × Nat × Nat) :=
  [(0,1,2,1),(0,2,4,3),(2,3,4,1),(0,4,8,7),(4,5,6,1),
   (4,6,8,3),(6,7,8,1),(0,8,18,17),(8,9,10,1),(8,10,12,3),
   (10,11,12,1),(8,12,18,9),(12,13,14,1),(12,14,18,5),
   (14,15,16,1),(14,16,18,3),(16,17,18,1)]
def covers (i j : Nat) : Nat :=
  (blocks.filter fun (l,m,h,_) => l ≤ i && i < m && m ≤ j && j < h).length
def grid : List (Nat × Nat) :=
  (List.range 18).flatMap fun i => (List.range 18).map fun j => (i,j)
set_option maxRecDepth 20000 in
set_option maxHeartbeats 0 in
theorem exact_pair_partition :
    grid.all (fun (i,j) => covers i j == (if i < j then 1 else 0)) = true := by decide
theorem ranks : (blocks.map fun (_,_,_,r) => r).sum = 59 := by decide
theorem product_count : 18 * 17 / 2 = 153 := by decide
theorem paid_reduction : (153 - 59 : Nat) * 42 * 4 = 15792 := by decide
theorem paid34 : (245801 : Nat) - 15792 = 230009 := by decide
theorem paid33 : (250181 : Nat) - 15792 = 234389 := by decide
theorem paid30 : (265409 : Nat) - 15792 = 249617 := by decide
theorem paid26 : (296453 : Nat) - 15792 = 280661 := by decide
theorem converter : (89778 : Nat) - (153-59)*42*2 = 81882 := by decide
theorem data_width : (840 : Nat) + 12 + 18 + 12 + 12 = 894 := by decide
-- Local characteristic-two accumulation; not a proof of the KMB evaluator.
theorem local_accumulation (a b c : Bool) :
    Bool.xor (Bool.xor a b) c = Bool.xor a (Bool.xor b c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem local_reversal (a b : Bool) :
    Bool.xor (Bool.xor a b) b = a := by cases a <;> cases b <;> decide
#print axioms exact_pair_partition
#print axioms ranks
#print axioms product_count
#print axioms paid_reduction
#print axioms paid34
#print axioms paid33
#print axioms paid30
#print axioms paid26
#print axioms converter
#print axioms data_width
#print axioms local_accumulation
#print axioms local_reversal
end BlockedLaurent
