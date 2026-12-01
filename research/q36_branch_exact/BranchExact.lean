import Std
set_option warningAsError true
namespace BranchExact
def select (g a b : Bool) : Bool := if g then a else b
theorem guarded_xor (g a b : Bool) :
    select g (a != b) a = (a != (g && b)) := by
  cases g <;> cases a <;> cases b <;> decide
theorem branch_and (g a b c d : Bool) :
    (select g a b && select g c d) = select g (a && c) (b && d) := by
  cases g <;> cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem branch_xor (g a b c d : Bool) :
    (select g a b != select g c d) = select g (a != c) (b != d) := by
  cases g <;> cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem guarded_reset (g a : Bool) :
    select g false a = (a && !g) := by
  cases g <;> cases a <;> decide
theorem hmr_affine_post (a b z t m : Bool)
    (h : (z != (a && b)) = t) :
    ((m && z) != ((m && a && b) != (m && t))) = false := by
  cases a <;> cases b <;> cases z <;> cases t <;> cases m <;> simp_all
theorem disjoint_pivot (p q a b : Bool) (h : (p && q) = false) :
    ((p && a) != (q && b)) = ((p && a) || (q && b)) := by
  cases p <;> cases q <;> cases a <;> cases b <;> simp_all
theorem shared_phase (g h a b u v : Bool) :
    ((g && a && b && u) != (h && a && b && v)) =
      (a && b && ((g && u) != (h && v))) := by
  cases g <;> cases h <;> cases a <;> cases b <;> cases u <;> cases v <;> decide
def paid (g : Bool) : Nat := if g then 1 else 0
theorem branch_paid (g h : Bool) :
    paid g = paid (g && h) + paid (g && !h) := by
  cases g <;> cases h <;> decide
theorem union_paid (g h : Bool) :
    paid g + paid h = paid (g || h) + paid (g && h) := by
  cases g <;> cases h <;> decide
#print axioms guarded_xor
#print axioms branch_and
#print axioms branch_xor
#print axioms guarded_reset
#print axioms hmr_affine_post
#print axioms disjoint_pivot
#print axioms shared_phase
#print axioms branch_paid
#print axioms union_paid
end BranchExact
