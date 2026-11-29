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
theorem witness_cx (take a b w t : Bool) (h : w = (a && b)) :
    (t ^^ (take && (a && b))) = (t ^^ (take && w)) := by rw [h]
theorem witness_cz (take a b w c : Bool) (h : w = (a && b)) :
    (take && (a && b) && c) = (take && w && c) := by rw [h]
theorem witness_distribution (a b c : Bool) :
    ((a ^^ b) && c) = ((a && c) ^^ (b && c)) := by
  cases a <;> cases b <;> cases c <;> decide
theorem witness_square (a b : Bool) :
    ((a ^^ b) && (a ^^ b)) = (a ^^ b) := by
  cases a <;> cases b <;> decide
#print axioms witness_cx
#print axioms witness_cz
#print axioms witness_distribution
#print axioms witness_square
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
theorem pair_cx (take a b w₀ w₁ t : Bool) (h : (a && b) = (w₀ ^^ w₁)) :
    ((t ^^ (take && w₀)) ^^ (take && w₁)) = (t ^^ (take && (a && b))) := by
  rw [h]
  cases take <;> cases w₀ <;> cases w₁ <;> cases t <;> decide

theorem pair_cz (take a b w₀ w₁ c : Bool) (h : (a && b) = (w₀ ^^ w₁)) :
    (((take && w₀) && c) ^^ ((take && w₁) && c)) = ((take && (a && b)) && c) := by
  rw [h]
  cases take <;> cases w₀ <;> cases w₁ <;> cases c <;> decide

theorem pair_cz_alias (take w c : Bool) :
    (((take && c) && c) ^^ ((take && w) && c)) =
      ((take && c) ^^ ((take && w) && c)) := by
  cases take <;> cases w <;> cases c <;> decide

theorem reset_deletion_changes_next_coin :
    ([true, false] : List Bool).head? ≠
      ([true, false] : List Bool).tail.head? := by decide

#print axioms pair_cx
#print axioms pair_cz
#print axioms pair_cz_alias
#print axioms reset_deletion_changes_next_coin
end Sparse24Dataflow
