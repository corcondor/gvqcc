import Std
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace ProjectedTensorAudit
def wedgeRow (a b i : Nat) : Nat :=
  Nat.xor (if a.testBit i then b else 0) (if b.testBit i then a else 0)
def groupA : List (Nat × Nat × Nat) :=
  [(1,2,1),(4,8,2),(11,13,4),(16,32,8),(35,49,15)]
def groupB : List (Nat × Nat × Nat) :=
  [(1,2,1),(4,8,2),(14,7,4),(16,32,8),(50,19,15)]
def odd (m d : Nat) : Bool :=
  (List.range 4).foldl (fun r i => Bool.xor r (m.testBit i && d.testBit i)) false
def slice (ts : List (Nat × Nat × Nat)) (m i : Nat) : Nat :=
  ts.foldl (fun r (a,b,d) =>
    if odd m d then Nat.xor r (wedgeRow a b i) else r) 0
def span (rs : List Nat) : List Nat :=
  rs.foldl (fun xs r => xs ++ xs.map (Nat.xor r)) [0]
def spanSize (ts : List (Nat × Nat × Nat)) (m : Nat) : Nat :=
  let xs := span ((List.range 6).map (slice ts m))
  ((List.range 64).filter (fun x => xs.contains x)).length
def sizes (ts : List (Nat × Nat × Nat)) : List Nat :=
  (List.range 15).map (fun m => spanSize ts (m+1))
theorem groupA_exact :
  sizes groupA = [16,16,16,16,16,16,64,16,16,16,64,16,64,16,64] := by decide
theorem groupB_exact :
  sizes groupB = [16,16,16,16,16,16,64,16,16,16,64,16,64,16,64] := by decide
theorem no_rank_two_slice_A :
  (sizes groupA).all (fun n => decide (n > 4)) = true := by decide
theorem no_rank_two_slice_B :
  (sizes groupB).all (fun n => decide (n > 4)) = true := by decide
theorem common_factor (a b c : Bool) :
  Bool.xor (a && b) (a && c) = (a && Bool.xor b c) := by
  cases a <;> cases b <;> cases c <;> decide
#print axioms groupA_exact
#print axioms groupB_exact
#print axioms no_rank_two_slice_A
#print axioms no_rank_two_slice_B
#print axioms common_factor
end ProjectedTensorAudit
