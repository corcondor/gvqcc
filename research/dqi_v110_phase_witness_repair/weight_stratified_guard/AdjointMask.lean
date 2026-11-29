import Std

namespace AdjointMask
def add (a b : Bool) : Bool := Bool.xor a b

theorem offsetCancels (base signal debt : Bool) :
    add (add base debt) (add (add base signal) debt) = signal := by
  cases base <;> cases signal <;> cases debt <;> decide

theorem changedBitDiscriminates (baseInput baseOutput signal debtIn debtOut : Bool) :
    add (add baseInput debtIn) (add (add baseInput signal) debtIn) ≠
      add (add baseOutput debtOut) (add (add baseOutput (!signal)) debtOut) := by
  simp only [offsetCancels]
  cases signal <;> decide

theorem affineParallelogram (base u w debt : Bool) :
    add (add (add base debt) (add (add base u) debt))
        (add (add (add base w) debt) (add (add (add base w) u) debt)) = false := by
  simp only [offsetCancels]
  cases u <;> decide

#print axioms offsetCancels
#print axioms changedBitDiscriminates
#print axioms affineParallelogram
end AdjointMask
