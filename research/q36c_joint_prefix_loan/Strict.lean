import Std
set_option autoImplicit false
namespace JointPrefixStrict
def x (a b : Bool) := Bool.xor a b
theorem highest_guard (m3 m4 a b c d : Bool) :
    x (m3 && a && b && c) (m4 && a && b && c && d) =
      (if m4 then x (m3 && a && b && c) (a && b && c && d)
       else if m3 then a && b && c else false) := by
  cases m3 <;> cases m4 <;> cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem factor (m n p d : Bool) :
    x (m && p) (n && p && d) = (p && x m (n && d)) := by
  cases m <;> cases n <;> cases p <;> cases d <;> decide
theorem balanced_root (a b c d e f : Bool) :
    ((a && b && c) && (d && e && f)) = (a && b && c && d && e && f) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases f <;> decide
theorem repay_roots (p m n r s : Bool) :
    x (x (x (x p (m && r)) (n && s)) (m && r)) (n && s) = p := by
  cases p <;> cases m <;> cases n <;> cases r <;> cases s <;> decide
theorem borrowed_debt (w u v m c : Bool) :
    (if c then m && x (x w (u && v)) (u && v)
     else x (m && x w (u && v)) (m && u && v)) = (m && w) := by
  cases w <;> cases u <;> cases v <;> cases m <;> cases c <;> decide
-- For (m3,m4) = (0,0),(1,0),(0,1),(1,1), separate costs 0,1,2,3;
-- joint costs 0,1,2,2, so the gain is exactly 1/4 conditional paid.
theorem joint_cost : (0+1+2+3 : Nat) - (0+1+2+2) = 1 := by decide
theorem balanced_cost : (26 : Nat) - 24 = 2 := by decide
theorem two_region_cost : (130-127 : Nat) + (136-133) = 6 := by decide
#print axioms highest_guard
#print axioms factor
#print axioms balanced_root
#print axioms repay_roots
#print axioms borrowed_debt
#print axioms joint_cost
#print axioms balanced_cost
#print axioms two_region_cost
end JointPrefixStrict
