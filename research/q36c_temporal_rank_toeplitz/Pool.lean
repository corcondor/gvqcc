import Std
set_option autoImplicit false
namespace TemporalRankPool

def bx (a b : Bool) : Bool := Bool.xor a b

def pool : List Bool → Bool
  | [] => false
  | a :: xs => bx a (pool xs)

theorem pool_factor (a : Bool) (xs : List Bool) :
    pool (xs.map (fun b => a && b)) = (a && pool xs) := by
  induction xs with
  | nil => cases a <;> rfl
  | cons b xs ih =>
    simp only [List.map_cons, pool, ih]
    generalize h : pool xs = s
    cases a <;> cases b <;> cases s <;> decide

-- One exact pivot elimination in an outer-product sum. Applied twice
-- (once to each factor), this is the algebraic basis of rank pooling.
theorem outer_pivot (r s d e : Bool) :
    bx (r && d) (s && e) =
      bx (r && bx d e) (bx s r && e) := by
  cases r <;> cases s <;> cases d <;> cases e <;> decide

theorem shear_common_line (a b : Bool) :
    (a && b) = bx ((bx a b) && a) a := by
  cases a <;> cases b <;> decide

theorem affine_expand (u v c d : Bool) :
    (bx u c && bx v d) =
      bx (u && v) (bx (bx (c && v) (d && u)) (c && d)) := by
  cases u <;> cases v <;> cases c <;> cases d <;> decide

theorem dirty_fanout (d p x : Bool) :
    bx (bx x d) (bx d p) = bx x p := by
  cases d <;> cases p <;> cases x <;> decide

-- Backward affine observation with a fresh nonlinear update.
abbrev State := Nat → Bool
abbrev RowMask := List Nat

def rowEval : RowMask → State → Bool
  | [], _ => false
  | i :: r, s => bx (s i) (rowEval r s)

theorem row_xor (r : RowMask) (x y : State) :
    rowEval r (fun i => bx (x i) (y i)) =
      bx (rowEval r x) (rowEval r y) := by
  induction r with
  | nil => rfl
  | cons i r ih =>
    simp only [rowEval, ih]
    generalize h1 : rowEval r x = a
    generalize h2 : rowEval r y = b
    cases x i <;> cases y i <;> cases a <;> cases b <;> decide

theorem row_scale (r : RowMask) (p : Bool) (d : State) :
    rowEval r (fun i => p && d i) = (p && rowEval r d) := by
  induction r with
  | nil => cases p <;> rfl
  | cons i r ih =>
    simp only [rowEval, ih]
    generalize h : rowEval r d = a
    cases p <;> cases d i <;> cases a <;> decide

theorem adjoint_product (r : RowMask) (s d : State) (a b : Bool) :
    rowEval r (fun i => bx (s i) (a && b && d i)) =
      bx (rowEval r s) ((a && b) && rowEval r d) := by
  rw [row_xor, row_scale]

-- A fixed recurrence can be combined with a rectangular Toeplitz row.
-- The seed may be arbitrary in this exact equality. A collision bound
-- additionally needs an independent, uniform seed and fixed residual.
def pull (m : Nat → RowMask) : RowMask → RowMask
  | [] => []
  | i :: r => m i ++ pull m r

theorem row_append (a b : RowMask) (s : State) :
    rowEval (a ++ b) s = bx (rowEval a s) (rowEval b s) := by
  induction a with
  | nil => simp [rowEval, bx]
  | cons i a ih =>
    simp only [List.cons_append, rowEval, ih]
    generalize h1 : rowEval a s = x
    generalize h2 : rowEval b s = y
    cases s i <;> cases x <;> cases y <;> decide

theorem pull_eval (m : Nat → RowMask) (r : RowMask) (s : State) :
    rowEval (pull m r) s = rowEval r (fun i => rowEval (m i) s) := by
  induction r with
  | nil => rfl
  | cons i r ih => simp only [pull, row_append, rowEval, ih]

theorem joint_product_observer
    (m : Nat → RowMask) (r : RowMask) (s d : State) (a b : Bool) :
    rowEval r (fun j => rowEval (m j) (fun i => bx (s i) (a && b && d i))) =
      bx (rowEval (pull m r) s) ((a && b) && rowEval (pull m r) d) := by
  rw [← pull_eval, adjoint_product]

theorem systematic_shear (a b : Bool) : bx (bx a b) b = a := by
  cases a <;> cases b <;> decide

#print axioms pool_factor
#print axioms outer_pivot
#print axioms shear_common_line
#print axioms affine_expand
#print axioms dirty_fanout
#print axioms adjoint_product
#print axioms joint_product_observer
#print axioms systematic_shear
end TemporalRankPool
