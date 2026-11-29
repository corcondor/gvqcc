import Std
namespace JointSketch

theorem xor_cancel (a b : Bool) : (a ^^ b) ^^ b = a := by
  cases a <;> cases b <;> decide

theorem phase_repay (m u v : Bool) :
    ((m && (u && v)) ^^ (m && u && v)) = false := by
  cases m <;> cases u <;> cases v <;> decide

theorem linear_scatter (u v a b : Bool) :
    ((u ^^ v) && (a ^^ b)) = ((u && a) ^^ (u && b) ^^ (v && a) ^^ (v && b)) := by
  cases u <;> cases v <;> cases a <;> cases b <;> decide

theorem pivot_index (i n j0 j : Nat) (h : j0 < j) (hj : j < n) :
    i+n-1-j < i+n-1-j0 := by omega

theorem pivot_distinct (i i' n j0 : Nat) (h : i < i') (hj : j0 < n) :
    i+n-1-j0 < i'+n-1-j0 := by omega

theorem paid_count : 3*2*3*42 + 7*(7+6)+5 = (852 : Nat) := by decide

theorem toeplitz_seed_count : 56+72-1 = (127 : Nat) := by decide

theorem width_count : 4*17*12+56+3+7+6 = (888 : Nat) := by decide

end JointSketch

#print axioms JointSketch.xor_cancel
#print axioms JointSketch.phase_repay
#print axioms JointSketch.linear_scatter
#print axioms JointSketch.pivot_index
#print axioms JointSketch.pivot_distinct
#print axioms JointSketch.paid_count
#print axioms JointSketch.toeplitz_seed_count
#print axioms JointSketch.width_count