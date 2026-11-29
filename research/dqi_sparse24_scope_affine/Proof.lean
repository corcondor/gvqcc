import Std
namespace Sparse24Dataflow
theorem equal_product (a : Bool) : (a && a) = a := by
  cases a <;> decide
theorem complement_product (a : Bool) : (a && !a) = false := by
  cases a <;> decide
theorem equal_control_phase (a b : Bool) : (a && a && b) = (a && b) := by
  cases a <;> cases b <;> decide
theorem complement_control_phase (a b : Bool) : (a && !a && b) = false := by
  cases a <;> cases b <;> decide
theorem ccx_to_cx (a t : Bool) : (t ^^ (a && a)) = (t ^^ a) := by
  cases a <;> cases t <;> decide
theorem xor_transport (a b c : Bool) : ((a ^^ b) ^^ c) = (a ^^ (b ^^ c)) := by
  cases a <;> cases b <;> cases c <;> decide
theorem scope_join (take old new known : Bool)
    (h₁ : old = known) (h₂ : new = known) :
    (if take then new else old) = known := by
  cases take <;> simp_all
theorem dead_overwrite (take old new last : Bool) :
    (let _x := if take then new else old; last) = last := by
  rfl
theorem conditional_self_flip (a : Bool) : (a ^^ a) = false := by
  cases a <;> decide
theorem conditional_self_flip_neg (a : Bool) : (a ^^ !a) = true := by
  cases a <;> decide
#print axioms equal_product
#print axioms complement_product
#print axioms equal_control_phase
#print axioms complement_control_phase
#print axioms ccx_to_cx
#print axioms xor_transport
#print axioms scope_join
#print axioms dead_overwrite
#print axioms conditional_self_flip
#print axioms conditional_self_flip_neg
end Sparse24Dataflow
