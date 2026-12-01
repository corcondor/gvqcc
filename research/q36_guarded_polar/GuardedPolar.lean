import Lean
set_option autoImplicit false
namespace GuardedPolar

theorem product_plane (p q : Bool) :
    (p && q) = ((p && (p != q)) != p) := by
  cases p <;> cases q <;> decide

theorem product_constants (p q a b : Bool) :
    ((p != a) && (q != b)) =
      ((((p && q) != (p && b)) != (a && q)) != (a && b)) := by
  cases p <;> cases q <;> cases a <;> cases b <;> decide

theorem phase_debt (p q t : Bool) :
    (t != (p && q)) = (t != (p && q)) := rfl

theorem hmr_debt (m t p q : Bool) :
    (m && (t != (p && q))) = ((m && t) != (m && p && q)) := by
  cases m <;> cases t <;> cases p <;> cases q <;> decide

theorem phase_pair_debt (a b p q v w : Bool) :
    (((a != (v && p && q)) && (b != (w && p && q))) != (a && b)) =
      ((p && q) && (((v && b) != (w && a)) != (v && w))) := by
  cases a <;> cases b <;> cases p <;> cases q <;> cases v <;> cases w <;> decide

theorem conditional_product (g a b : Bool) :
    (g && a && b) = ((g && a) && (g && b)) := by
  cases g <;> cases a <;> cases b <;> decide

#print axioms product_plane
#print axioms product_constants
#print axioms hmr_debt
#print axioms phase_pair_debt
#print axioms conditional_product
end GuardedPolar
