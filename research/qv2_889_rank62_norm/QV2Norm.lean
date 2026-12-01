import Std
set_option warningAsError true
namespace QV2Norm
def x (a b : Bool) : Bool := a != b
def bit (a : Bool) : Nat := if a then 1 else 0
def zero3 (a b c : Bool) : Bool := !a && !b && !c
theorem phase_fuse (m n a b c : Bool) :
    x (m && zero3 a b c) (n && zero3 a b c) =
      (x m n && zero3 a b c) := by
  cases m <;> cases n <;> cases a <;> cases b <;> cases c <;> decide
theorem guard_phase_fuse (g m n p : Bool) :
    x (g && m && p) (g && n && p) = (g && x m n && p) := by
  cases g <;> cases m <;> cases n <;> cases p <;> decide
theorem paid_identity (m n : Bool) :
    bit m + bit n = bit (x m n) + 2 * bit (m && n) := by
  cases m <;> cases n <;> decide
theorem record_restored (m n : Bool) : x (x m n) n = m := by
  cases m <;> cases n <;> decide
theorem split_factor (a b c d : Bool) :
    x (a && b && c) (d && b && c) = (x a d && b && c) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem flip_factor (a b c d e : Bool) :
    x (a && b && c) (a && d && e) =
      x (a && x b d && c) (a && d && x e c) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> decide
#print axioms phase_fuse
#print axioms guard_phase_fuse
#print axioms paid_identity
#print axioms record_restored
#print axioms split_factor
#print axioms flip_factor
end QV2Norm
