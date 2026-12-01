import Std
set_option warningAsError true
namespace StreamCare
theorem and_delta (a b da db : Bool) :
  (((a != da) && (b != db)) != (a && b)) =
    (((a && db) != (b && da)) != (da && db)) := by
  cases a <;> cases b <;> cases da <;> cases db <;> decide
theorem measured_delta (m a da : Bool) :
    ((m && (a != da)) != (m && a)) = (m && da) := by
  cases m <;> cases a <;> cases da <;> decide
theorem reset_delta (g a da : Bool) :
    (((a != da) && !g) != (a && !g)) = (da && !g) := by
  cases g <;> cases a <;> cases da <;> decide
theorem controlled_swap_delta (a b c da db dc g : Bool) :
    ((g && (a != da) && ((b != db) != (c != dc))) !=
     (g && a && (b != c))) =
    (g && (((a && (db != dc)) != (da && (b != c))) !=
      (da && (db != dc)))) := by
  cases a <;> cases b <;> cases c <;> cases da <;> cases db <;> cases dc <;> cases g <;> decide
theorem replace_on_care {α : Type} (f : Bool → α) (p q : Bool)
    (h : f false = f true ∨ p = q) : f p = f q := by
  rcases h with he | he
  · cases p <;> cases q <;> simp_all
  · exact congrArg f he
theorem skip_guard (p g obs : Bool) (h : p && obs && !g = false) :
    ((p && g) && obs) = (p && obs) := by
  cases p <;> cases g <;> cases obs <;> simp_all
theorem stream_affine (a b c : Bool) :
    ((a != b) != c) = (a != (b != c)) := by
  cases a <;> cases b <;> cases c <;> decide
#print axioms and_delta
#print axioms measured_delta
#print axioms reset_delta
#print axioms controlled_swap_delta
#print axioms replace_on_care
#print axioms skip_guard
#print axioms stream_affine
end StreamCare
