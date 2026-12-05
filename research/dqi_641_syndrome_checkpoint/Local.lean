import Init
namespace GVQCC.SyndromeCheckpoint
theorem checkpointCancel (x g : Bool) :
    Bool.xor (Bool.xor x g) g = x := by
  cases x <;> cases g <;> decide
theorem checkpointAdditive (a b c : Bool) :
    Bool.xor (Bool.xor a b) c = Bool.xor a (Bool.xor b c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem phaseAdjoint (a b m : Bool) :
    (m && Bool.xor a b) = Bool.xor (m && a) (m && b) := by
  cases a <;> cases b <;> cases m <;> decide
end GVQCC.SyndromeCheckpoint
#print axioms GVQCC.SyndromeCheckpoint.checkpointCancel
#print axioms GVQCC.SyndromeCheckpoint.checkpointAdditive
#print axioms GVQCC.SyndromeCheckpoint.phaseAdjoint
