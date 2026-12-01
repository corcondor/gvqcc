import Std
set_option warningAsError true
namespace GuardedTriangle
theorem prefix_mask (on lt : Bool) :
    (on != (on && lt)) = (on && !lt) := by
  cases on <;> cases lt <;> decide
theorem guarded_repayment (m p : Bool) :
    (if m then p else false) = (m && p) := by
  cases m <;> cases p <;> decide
theorem guarded_product_repay (m a b : Bool) :
    ((m && (a && b)) != (if m then a && b else false)) = false := by
  cases m <;> cases a <;> cases b <;> decide
theorem triangular_shear (d f n : Bool) :
    ((d != (f && n)) != (f && n)) = d := by
  cases d <;> cases f <;> cases n <;> decide
theorem add_commute (x a b : Bool) :
    ((x != a) != b) = ((x != b) != a) := by
  cases x <;> cases a <;> cases b <;> decide
theorem conditional_cost (n : Nat) : (if false then n else 0) + (if true then n else 0) = n := by simp
theorem static_delta : (3057811 : Nat) - 3039383 = 18428 := by decide
theorem native_panel_delta : (217104581 : Nat) - 210595635 = 6508946 := by decide
theorem independent_panel_delta : (11228281992 : Nat) - 10891645233 = 336636759 := by decide
theorem cross_products : (316040 : Nat) ≥ 42 * 6302 := by decide
#print axioms prefix_mask
#print axioms guarded_repayment
#print axioms guarded_product_repay
#print axioms triangular_shear
#print axioms add_commute
#print axioms conditional_cost
#print axioms static_delta
#print axioms native_panel_delta
#print axioms independent_panel_delta
#print axioms cross_products
end GuardedTriangle
