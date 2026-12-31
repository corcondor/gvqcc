import Std
namespace AdaptiveTrace
def xorFold : List Bool → Bool
  | [] => false
  | x :: xs => Bool.xor x (xorFold xs)

theorem row_xor_zero (r p : Bool) (hr : r = false) (hp : p = false) :
    Bool.xor r p = false := by subst r; subst p; decide

theorem eliminate_constraint (r p : Bool) (hr : r = true) (hp : p = true) :
    Bool.xor r p = false := by subst r; subst p; decide

theorem preserve_late_pivot (r p : Bool) (hp : p = false) :
    Bool.xor r p = r := by subst p; cases r <;> decide

theorem zero_group_shear (a b : Bool) :
    (a || Bool.xor a b) = (a || b) := by cases a <;> cases b <;> decide

theorem guarded_cache (g m p cache : Bool) :
    (if g then Bool.xor cache (m && p) else cache) =
    Bool.xor cache (g && m && p) := by
  cases g <;> cases m <;> cases p <;> cases cache <;> decide

theorem pivot_from_relation (xs : List Bool) (p : Bool)
    (h : Bool.xor (xorFold xs) p = false) : xorFold xs = p := by
  cases he : xorFold xs <;> cases p <;> simp_all

theorem pivot_clear (a p : Bool) (h : a = p) :
    Bool.xor a p = false := by subst a; cases p <;> decide

theorem mask_repayment (m p phase : Bool) :
    Bool.xor (Bool.xor phase (m && p)) (m && p) = phase := by
  cases m <;> cases p <;> cases phase <;> decide

theorem balanced_zero_tree (a b c d e f : Bool) :
    (((a && b) && (c && d)) && (e && f)) =
      (a && b && c && d && e && f) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases f <;> decide

theorem exact_fallback (overflow active : Bool) :
    ((if overflow then false else active) && overflow) = false := by
  cases overflow <;> cases active <;> decide

theorem adaptive_delta (paid saved : Nat) (h : saved ≤ paid) :
    paid - (paid - saved) = saved := by omega

theorem width : 865 + 10 + 14 = (889 : Nat) := by decide

#print axioms row_xor_zero
#print axioms eliminate_constraint
#print axioms preserve_late_pivot
#print axioms zero_group_shear
#print axioms guarded_cache
#print axioms pivot_from_relation
#print axioms pivot_clear
#print axioms mask_repayment
#print axioms balanced_zero_tree
#print axioms exact_fallback
#print axioms adaptive_delta
#print axioms width
end AdaptiveTrace
