import Std
set_option warningAsError true
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace DegreeIndependent
abbrev Block := Nat × Nat × Nat
def blocks : List Block := [(33,34,35),(31,33,35),(31,32,33),(28,31,35),(29,30,31),(28,29,31),(24,28,35),(26,27,28),(24,26,28),(24,25,26),(16,24,35),(22,23,24),(20,22,24),(20,21,22),(16,20,24),(18,19,20),(16,18,20),(16,17,18),(0,16,35),(14,15,16),(12,14,16),(12,13,14),(8,12,16),(10,11,12),(8,10,12),(8,9,10),(0,8,16),(6,7,8),(4,6,8),(4,5,6),(0,4,8),(2,3,4),(0,2,4),(0,1,2)]
def pairs (b : Block) : List (Nat × Nat) :=
  (List.range (b.2.1-b.1)).flatMap fun i =>
    (List.range (b.2.2-b.2.1)).map fun j => (b.1+i,b.2.1+j)
def allPairs : List (Nat × Nat) :=
  (List.range 35).flatMap fun j => (List.range j).map fun i => (i,j)
def readSafe (written : List Nat) : List Block → Bool
  | [] => true
  | b::bs =>
    ((List.range (b.2.1-b.1)).all fun i => !(written.contains (b.1+i))) &&
    readSafe ((List.range (b.2.2-b.2.1)).map (fun j => b.2.1+j) ++ written) bs
def covers (b : Block) (p : Nat × Nat) : Bool :=
  decide (b.1 ≤ p.1) && decide (p.1 < b.2.1) &&
  decide (b.2.1 ≤ p.2) && decide (p.2 < b.2.2)
theorem partition_exact :
  (blocks.map (fun b => (b.2.1-b.1)*(b.2.2-b.2.1))).foldl (· + ·) 0 = 595 ∧
  (allPairs.all fun p => (blocks.filter (fun b => covers b p)).length == 1) = true := by decide
theorem original_sources : readSafe [] blocks = true := by decide
theorem all_blocks_valid :
  (blocks.all fun b => decide (b.1 < b.2.1) && decide (b.2.1 < b.2.2) && decide (b.2.2 <= 35)) = true := by decide
def products (b : Block) : Nat :=
  min ((b.2.1-b.1)*(b.2.2-b.2.1)) (b.2.2-b.1-1)
theorem budget : (blocks.map products).foldl (· + ·) 0 = 147 := by decide
theorem multiply_add_inverse (s a : Bool) : ((s != a) != a) = s := by
  cases s <;> cases a <;> decide
theorem field_independent_triangle (s a b : Bool) :
  ((s != a) != b) = ((s != b) != a) := by
  cases s <;> cases a <;> cases b <;> decide
theorem product_budget : 595 * 42 - 147 * 42 = (18816 : Nat) := by decide
theorem total_roundtrip_budget : 2 * (595*42 - 147*42) = (37632 : Nat) := by decide
#print axioms partition_exact
#print axioms original_sources
#print axioms all_blocks_valid
#print axioms budget
#print axioms multiply_add_inverse
#print axioms field_independent_triangle
#print axioms product_budget
#print axioms total_roundtrip_budget
end DegreeIndependent
