import Std
namespace ConditionalPivot
theorem recover (a b c : Bool) (h : (a && c) = false) :
    (a && b) = (a && Bool.xor b c) := by
  cases a <;> cases b <;> cases c <;> first | rfl | cases h
theorem invariant_pair (b c t : Bool) :
    Bool.xor (Bool.xor b t) (Bool.xor c t) = Bool.xor b c := by
  cases b <;> cases c <;> cases t <;> rfl
theorem toggle_twice (x p : Bool) :
    Bool.xor (Bool.xor x p) p = x := by
  cases x <;> cases p <;> rfl
theorem hmr_repair (phase b x : Bool) :
    Bool.xor (Bool.xor phase (b && x)) (b && x) = phase := by
  cases phase <;> cases b <;> cases x <;> rfl
theorem majority_or (a b t : Bool) :
    Bool.xor t (a || b) = Bool.xor (Bool.xor (Bool.xor t a) b) (a && b) := by
  cases a <;> cases b <;> cases t <;> rfl
#print axioms recover
#print axioms invariant_pair
#print axioms toggle_twice
#print axioms hmr_repair
#print axioms majority_or
end ConditionalPivot
