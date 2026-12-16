import Lean

namespace QV2CoherentReturn
def x (a b : Bool) : Bool := Bool.xor a b

-- Cache the shared product on a clean host. The last target is initially clean.
theorem coherent_return (p t : Bool) :
    let h := p
    let t1 := x t h
    let t2 := x false h
    (t1, t2, x h t2) = (x t p, p, false) := by
  cases p <;> cases t <;> decide

-- An affine change of the two control coordinates changes the product by
-- a linear Boolean correction.  These are generators of the affine charts.
theorem shear (a b : Bool) : (x a b && b) = x (a && b) b := by
  cases a <;> cases b <;> decide

theorem shift (a b : Bool) : ((!a) && b) = x (a && b) b := by
  cases a <;> cases b <;> decide

theorem swap_controls (a b : Bool) : (a && b) = (b && a) := by
  cases a <;> cases b <;> decide

-- p denotes the shared chart product; d1 and d2 the respective linear corrections.
theorem chart_return (p d1 d2 t : Bool) :
    let h := x (x p d1) d1
    let t1 := x (x t h) d1
    let t2 := x h d2
    (t1, t2, x (x h t2) d2) = (x t (x p d1), x p d2, false) := by
  cases p <;> cases d1 <;> cases d2 <;> cases t <;> decide

theorem phase_guard_parity (a b p : Bool) :
    x (a && p) (b && p) = (x a b && p) := by
  cases a <;> cases b <;> cases p <;> decide

theorem clean_transfer (p : Bool) :
    (x p (x false p), x false p) = (false, p) := by
  cases p <;> decide

#print axioms coherent_return
#print axioms shear
#print axioms shift
#print axioms swap_controls
#print axioms chart_return
#print axioms phase_guard_parity
#print axioms clean_transfer
end QV2CoherentReturn
