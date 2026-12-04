import Std
namespace C44.MatchedControl
/-- The physical operation is CNOT selection[4] to selection[0]. -/
def relabel (a : BitVec 11) : BitVec 11 := if a.getLsbD 4 then a ^^^ 1 else a

/-- 0 is the head, 1 through 9 index 127-address groups, 10 is padding. -/
def block (a : BitVec 11) : Nat :=
  if a.toNat < 76 then 0 else if a.toNat < 1219 then 1 + (a.toNat-76)/127 else 10

set_option maxRecDepth 24000
set_option maxHeartbeats 2400000

theorem involution : ∀ a : BitVec 11, relabel (relabel a) = a := by decide +kernel
theorem block_preserved : ∀ a : BitVec 11, block (relabel a) = block a := by decide +kernel

end C44.MatchedControl
#print axioms C44.MatchedControl.involution
#print axioms C44.MatchedControl.block_preserved
