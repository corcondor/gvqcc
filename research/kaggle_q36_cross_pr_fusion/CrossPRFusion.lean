import Std
set_option warningAsError true
namespace CrossPRFusion

def x (a b : Bool) : Bool := a != b
theorem affine_defect (a b d : Bool) :
    x (x a d) b = x (x a b) d := by
  cases a <;> cases b <;> cases d <;> decide
theorem cx_defect (a b e f : Bool) :
    x (x a e) (x b f) = x (x a b) (x e f) := by
  cases a <;> cases b <;> cases e <;> cases f <;> decide
theorem hmr_pullback (q a b m g : Bool) :
    x (m && x q (g && a && b)) (m && q) = (m && g && a && b) := by
  cases q <;> cases a <;> cases b <;> cases m <;> cases g <;> decide
theorem cz_defect (u v d e : Bool) :
    x ((x u d) && (x v e)) (u && v) = x (x (u && e) (v && d)) (d && e) := by
  cases u <;> cases v <;> cases d <;> cases e <;> decide
theorem product_distribute (a b c d : Bool) :
    ((x a b) && (x c d)) = x (x (a && c) (a && d)) (x (b && c) (b && d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem pullback_measure_before_toggle (q p m : Bool) :
    (m && x q p) = x (m && q) (m && p) := by
  cases q <;> cases p <;> cases m <;> decide
theorem duplicate_guard (g a b : Bool) :
    (g && g && a && b) = (g && a && b) := by
  cases g <;> cases a <;> cases b <;> decide
theorem width_cost_budget (p extra : Nat) (h : 35 * extra < p) :
    35 * (p + extra) < 36 * p := by omega
#print axioms affine_defect
#print axioms cx_defect
#print axioms hmr_pullback
#print axioms cz_defect
#print axioms product_distribute
#print axioms pullback_measure_before_toggle
#print axioms duplicate_guard
#print axioms width_cost_budget
end CrossPRFusion
