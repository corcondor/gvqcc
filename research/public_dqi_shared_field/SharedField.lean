import Lean
set_option autoImplicit false
namespace SharedField
theorem flip (a b c d e : Bool) :
    (((a && b && c) != (a && d && e))) =
      (((a && (b != d) && c) != (a && d && (e != c)))) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> decide

theorem merge (a b c d : Bool) :
    ((a && b && c) != (a && b && d)) =
      (a && b && (c != d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem flip_other_axis (a b c d e : Bool) :
    ((a && b && c) != (d && b && e)) =
      (((a != d) && b && c) != (d && b && (e != c))) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> decide

theorem width_gate (oldQ newQ oldT newT : Nat) (r : Nat)
    (h : newQ * newQ * newT < oldQ * oldQ * oldT)
    (hr : 0 < r) :
    r * (newQ * newQ * newT) < r * (oldQ * oldQ * oldT) := by
  exact Nat.mul_lt_mul_of_pos_left h hr

#print axioms flip
#print axioms merge
#print axioms flip_other_axis
#print axioms width_gate
end SharedField
