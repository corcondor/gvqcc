import Std

/-! Exact finite-change certificates for entry words and density-fitting factors.
The rational statements apply entrywise to rational test data. They do not
bound the float error of a physical evaluator. -/
namespace C44.JointExchange

/-- A row exchange changes the orbital dictionary D and coefficient matrix W
at once. The bilinear mixed term is needed, even for one changed row. -/
def change (a w da dw : Rat) : Rat := a*dw + da*w + da*dw

theorem change_exact (a w da dw : Rat) :
    (a+da)*(w+dw) = a*w + change a w da dw := by
  unfold change
  grind

structure Entry where
  a : Rat
  w : Rat
  da : Rat
  dw : Rat

def total (f : Entry → Rat) : List Entry → Rat
  | [] => 0
  | x :: xs => f x + total f xs

/-- Sum over all rows of an orbital group. Use once per column of W. -/
theorem factor_update (xs : List Entry) :
    total (fun e => (e.a+e.da)*(e.w+e.dw)) xs =
    total (fun e => e.a*e.w) xs +
    total (fun e => change e.a e.w e.da e.dw) xs := by
  induction xs with
  | nil => simp [total, Rat.zero_add]
  | cons x xs ih =>
    simp only [total]
    rw [ih, change_exact x.a x.w x.da x.dw]
    grind

/-- Sum over the 44 columns for one entry of the updated Gram matrix. -/
theorem gram_update (xs : List Entry) :
    total (fun e => (e.a+e.da)*(e.w+e.dw)) xs -
    total (fun e => e.a*e.w) xs =
    total (fun e => change e.a e.w e.da e.dw) xs := by
  rw [factor_update]
  grind

/-- The squared residual change for an entry after subtracting a Gram update. -/
theorem squared_error (residual delta : Rat) :
    (residual-delta)*(residual-delta)-residual*residual
      = delta*delta - 2*residual*delta := by grind

/-- Changing both adjacent absolute bank words induces this change in the
differential loader. Verification can be performed independently per bit. -/
theorem adjacent_delta (previous current dp dc : Bool) :
  ((previous ^^ dp) ^^ (current ^^ dc)) =
    ((previous ^^ current) ^^ (dp ^^ dc)) := by
  cases previous <;> cases current <;> cases dp <;> cases dc <;> rfl

/-- Streaming the changed incoming word through the changed differential
restores the desired outgoing word, including coincident endpoint changes. -/
theorem adjacent_apply (previous current dp dc : Bool) :
  ((previous ^^ dp) ^^ ((previous ^^ current) ^^ (dp ^^ dc))) =
    (current ^^ dc) := by
  cases previous <;> cases current <;> cases dp <;> cases dc <;> rfl

end C44.JointExchange

#print axioms C44.JointExchange.change_exact
#print axioms C44.JointExchange.factor_update
#print axioms C44.JointExchange.gram_update
#print axioms C44.JointExchange.squared_error
#print axioms C44.JointExchange.adjacent_delta
#print axioms C44.JointExchange.adjacent_apply
