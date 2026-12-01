import Std
set_option autoImplicit false
namespace Q36cClassicalDifferential
def x (a b : Bool) := Bool.xor a b
theorem cx (u v p d e g : Bool) :
    x (x v (p && e)) (g && x u (p && d)) =
      x (x v (g && u)) (p && x e (g && d)) := by
  cases u <;> cases v <;> cases p <;> cases d <;> cases e <;> cases g <;> decide
theorem z (v a b d g : Bool) :
    (g && x v (a && b && d)) =
      x (g && v) (g && d && a && b) := by
  cases v <;> cases a <;> cases b <;> cases d <;> cases g <;> decide
theorem cz_source (v a b d g : Bool) :
    (g && a && x v (a && b && d)) =
      x (g && a && v) (g && d && a && b) := by
  cases v <;> cases a <;> cases b <;> cases d <;> cases g <;> decide
theorem hmr (v a b d g m : Bool) :
    (g && m && x v (a && b && d)) =
      x (g && m && v) (g && m && d && a && b) := by
  cases v <;> cases a <;> cases b <;> cases d <;> cases g <;> cases m <;> decide
theorem reset_difference (v p d g : Bool) :
    (!g && x v (p && d)) = x (!g && v) (p && !g && d) := by
  cases v <;> cases p <;> cases d <;> cases g <;> decide
theorem swap (a b p d e g : Bool) :
    x (x a (p && d)) (g && x (x a (p && d)) (x b (p && e))) =
      x (x a (g && x a b)) (p && x d (g && x d e)) := by
  cases a <;> cases b <;> cases p <;> cases d <;> cases e <;> cases g <;> decide
#print axioms cx
#print axioms z
#print axioms cz_source
#print axioms hmr
#print axioms reset_difference
#print axioms swap
end Q36cClassicalDifferential
