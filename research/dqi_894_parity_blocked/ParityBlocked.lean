import Lean
set_option autoImplicit false
set_option maxRecDepth 65536
set_option maxHeartbeats 0
namespace ParityBlocked
def blocks : List (Nat × Nat × Nat × Nat × Nat × Nat × Nat) :=
  [(0,1,4,0,1,1,1),(1,2,4,1,1,1,1),(0,4,8,0,2,2,3),
   (0,4,8,1,2,2,3),(4,5,8,0,1,1,1),(5,6,8,1,1,1,1),
   (0,8,17,0,4,5,8),(0,8,17,1,4,4,7),(8,9,12,0,1,1,1),
   (9,10,12,1,1,1,1),(8,12,17,0,2,3,4),(8,12,17,1,2,2,3),
   (12,13,17,0,1,2,2),(13,14,17,1,1,1,1),(14,15,17,0,1,1,1)]
def covers (i j : Nat) : Nat :=
  (blocks.filter fun (l,m,h,p,_,_,_) =>
    l ≤ i && i < m && m ≤ j && j < h && i % 2 == p && j % 2 == p).length
def grid : List (Nat × Nat) :=
  (List.range 17).flatMap fun i => (List.range 17).map fun j => (i,j)
theorem exact_parity_partition :
  grid.all (fun (i,j) => covers i j == (if i < j && i % 2 == j % 2 then 1 else 0)) = true := by decide
theorem original_products :
  (grid.filter fun (i,j) => i < j && i % 2 == j % 2).length = 64 := by decide
theorem blocked_products : (blocks.map fun (_,_,_,_,_,_,r) => r).sum = 38 := by decide
theorem block_cardinalities : (blocks.map fun (_,_,_,_,s,t,_) => s*t).sum = 64 := by decide
theorem parity_paid : (64 - 38 : Nat) * 42 * 2 = 2184 := by decide
theorem inverse_paid : (66 - 64 : Nat) * 71 * 2 = 284 := by decide
theorem converter_paid : (81882 : Nat) - 26*42 - 2*71 = 80648 := by decide
theorem whole_gain : (81882 - 80648 : Nat) * 2 = 2468 := by decide
theorem full34 : (230009 : Nat) - 2468 - 4 = 227537 := by decide
theorem full33 : (234389 : Nat) - 2468 = 231921 := by decide
theorem full30 : (249617 : Nat) - 2468 = 247149 := by decide
theorem full26 : (280661 : Nat) - 2468 = 278193 := by decide
theorem width : (840 : Nat) + 12 + 18 + 12 + 12 = 894 := by decide
theorem accumulate (a b c : Bool) :
  Bool.xor (Bool.xor a b) c = Bool.xor a (Bool.xor b c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem phase_cancel (m a b p : Bool) :
  Bool.xor (Bool.xor p (m && a && b)) (m && a && b) = p := by
  cases m <;> cases a <;> cases b <;> cases p <;> decide
#print axioms exact_parity_partition
#print axioms original_products
#print axioms blocked_products
#print axioms block_cardinalities
#print axioms parity_paid
#print axioms inverse_paid
#print axioms converter_paid
#print axioms whole_gain
#print axioms full34
#print axioms full33
#print axioms full30
#print axioms full26
#print axioms width
#print axioms accumulate
#print axioms phase_cancel
end ParityBlocked
