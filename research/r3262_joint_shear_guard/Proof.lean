import Std
namespace JointShearGuard

-- Guarded bit flips have no effect when the guard is false.
theorem dead_guard (s a b : Bool) :
    (s ^^ (false && a && b)) = s := by
  cases s <;> cases a <;> cases b <;> decide

theorem dead_phase (p a b c : Bool) :
    (p ^^ (false && a && b && c)) = p := by
  cases p <;> cases a <;> cases b <;> cases c <;> decide

-- A shared product is an exact single nonlinear shear into two directions.
theorem shared_product (s t a b : Bool) :
    ((s ^^ (a && b)), (t ^^ (a && b))) =
    ((s ^^ (a && b)), ((t ^^ s) ^^ (s ^^ (a && b)))) := by
  cases s <;> cases t <;> cases a <;> cases b <;> decide

-- If two transported factors share a linear form, their quadratic sum factors.
theorem shared_factor (a b c : Bool) :
    ((a && b) ^^ (a && c)) = (a && (b ^^ c)) := by
  cases a <;> cases b <;> cases c <;> decide

-- Guard-XOR fusion is sound only for equal controlled operations.
theorem guard_xor (a b p q : Bool) :
    ((q ^^ (a && p)) ^^ (b && p)) = (q ^^ ((a ^^ b) && p)) := by
  cases a <;> cases b <;> cases p <;> cases q <;> decide

-- An observed guard refinement is not a proof: require the actual implication.
theorem refine_guard (g h p q : Bool) (H : (g && p && !h) = false) :
    (q ^^ (g && p)) = (q ^^ (g && h && p)) := by
  cases g <;> cases h <;> cases p <;> cases q <;> simp_all

-- An identically zero phase branch contributes neither a sign nor paid executions.
theorem zero_execution (g : Bool) (h : g = false) :
    (if g then (1 : Nat) else 0) = 0 := by
  simp [h]

#print axioms dead_guard
#print axioms dead_phase
#print axioms shared_product
#print axioms shared_factor
#print axioms guard_xor
#print axioms refine_guard
#print axioms zero_execution
end JointShearGuard
