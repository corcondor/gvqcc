import Init

namespace LongDistanceProjection

def agrees (pivot : Bool) (tail : List Bool) : Bool :=
  tail.all (fun x => !(x ^^ pivot))

def allZero (word : List Bool) : Bool := word.all (fun x => !x)
def allOne (word : List Bool) : Bool := word.all (fun x => x)

/-- Comparing every bit to the pivot has precisely the two constant words. -/
theorem kernel (pivot : Bool) (tail : List Bool) :
    agrees pivot tail = (allZero (pivot :: tail) || allOne (pivot :: tail)) := by
  cases pivot <;> simp [agrees, allZero, allOne]

/-- The projected phase differs from an exact zero check only on the one word. -/
theorem phase_difference (pivot : Bool) (tail : List Bool) :
    (agrees pivot tail ^^ allZero (pivot :: tail)) = allOne (pivot :: tail) := by
  cases pivot <;> simp [agrees, allZero, allOne]

/-- The pivot addition is its own inverse and can be uncomputed on dirty data. -/
theorem undo_deviation (pivot x : Bool) : ((x ^^ pivot) ^^ pivot) = x := by
  cases pivot <;> cases x <;> rfl

#print axioms kernel
#print axioms phase_difference
#print axioms undo_deviation

end LongDistanceProjection
