import Lean

namespace QV2DuplicateRelease

def x (a b : Bool) : Bool := Bool.xor a b

-- Let p be the product stored on a host, t the previous terminal target,
-- and d the already-live duplicate of t. No measurement is required.
theorem release_duplicate (p t : Bool) :
    let t' := x t p
    (t', x (x p t') t) = (x t p, false) := by
  cases p <;> cases t <;> decide

theorem release_affine_chart (p d t : Bool) :
    let t' := x (x t p) d
    (t', x (x (x p t') t) d) = (x t (x p d), false) := by
  cases p <;> cases d <;> cases t <;> decide

theorem restored_borrow (p d t oldHost : Bool) :
    let h := x (x oldHost oldHost) p
    let t' := x (x t h) d
    let h' := x (x (x (x h t') t) d) oldHost
    (t', h') = (x t (x p d), oldHost) := by
  cases p <;> cases d <;> cases t <;> cases oldHost <;> decide

theorem measurement_phase_cancel (m p : Bool) :
    x (m && p) (m && p) = false := by
  cases m <;> cases p <;> decide

theorem paid_delta : 333684 - 333673 = 11 := by decide

#print axioms release_duplicate
#print axioms release_affine_chart
#print axioms restored_borrow
#print axioms measurement_phase_cancel
#print axioms paid_delta
end QV2DuplicateRelease
