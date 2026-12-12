import Std

/-! Algebraic part of the groupwise factor update, over exact rational data.
The first column carries the chosen one-body contraction. The remaining
columns have zero offset and can change to fit the two-body Gram residual.
The statements hold for any number of free columns, in particular 43. -/
namespace C44.FixedContraction

def dotPairs : List (Rat × Rat) → Rat
  | [] => 0
  | (x,y)::rest => x * y + dotPairs rest

theorem zeroOffsets (free : List Rat) :
    dotPairs (free.map (fun v => (v, (0 : Rat)))) = 0 := by
  induction free with
  | nil => rfl
  | cons v vs ih => simp [dotPairs, ih, Rat.mul_zero, Rat.zero_add]

/-- A row of a factor matrix, in the gauge with one nonzero offset. -/
def rowOffset (c scale : Rat) (free : List Rat) : Rat :=
  dotPairs ((c / scale, scale) :: free.map (fun x => (x, (0 : Rat))))

theorem contraction_preserved (c scale : Rat) (h : scale ≠ 0) (free : List Rat) :
    rowOffset c scale free = c := by
  simp [rowOffset, dotPairs, zeroOffsets, Rat.div_mul_cancel h, Rat.add_zero]

theorem arbitrary_free_refit (c oldScale newScale : Rat) (ho : oldScale ≠ 0)
    (hn : newScale ≠ 0) (oldFree newFree : List Rat) :
    rowOffset c newScale newFree = rowOffset c oldScale oldFree := by
  rw [contraction_preserved _ _ hn,contraction_preserved _ _ ho]

/-- The Gram matrix is a rank-one carrier plus the Gram of the free
    columns. Evaluate the identity at two arbitrary group row indices. -/
theorem gram_entry (left right scale : Rat) (free : List (Rat × Rat)) :
    dotPairs ((left/scale, right/scale)::free) =
    (left/scale)*(right/scale) + dotPairs free := rfl

end C44.FixedContraction

#print axioms C44.FixedContraction.zeroOffsets
#print axioms C44.FixedContraction.contraction_preserved
#print axioms C44.FixedContraction.arbitrary_free_refit
#print axioms C44.FixedContraction.gram_entry
