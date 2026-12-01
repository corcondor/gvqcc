import Std

namespace FixedHistoryMaskStream

theorem xor_interchange (a b c d : Bool) :
    ((a ^^ b) ^^ (c ^^ d)) = ((a ^^ c) ^^ (b ^^ d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

-- Every public coefficient is included in its low-column liveness OR.
theorem guarded_echo (d p f c other : Bool) :
    ((f && d && c) ^^ (f && (d ^^ ((c || other) && p)) && c))
      = (f && p && c) := by
  cases d <;> cases p <;> cases f <;> cases c <;> cases other <;> decide

theorem restore_guarded (d p g : Bool) :
    ((d ^^ (g && p)) ^^ (g && p)) = d := by
  cases d <;> cases p <;> cases g <;> decide

-- HMR is applied to the clean target, not a dirty dictionary coordinate.
theorem guarded_hmr (g a b m : Bool) :
    ((m && (g && a && b)) ^^ (g && (m && (a && b)))) = false := by
  cases g <;> cases a <;> cases b <;> cases m <;> decide

theorem parent_live (direct child : Bool) :
    (child && !(direct || child)) = false := by
  cases direct <;> cases child <;> decide

theorem dead_coefficient (c other f : Bool) :
    (c && (f && !(c || other))) = false := by
  cases c <;> cases other <;> cases f <;> decide

-- For the six streamed variables, a path with all six has its first
-- two-variable prefix cached. Every other path has at most five variables.
def pathDepth (mask : Nat) : Nat :=
  ((List.range 6).filter (fun i => mask.testBit i)).length - 1 -
    (if mask.testBit 0 && mask.testBit 1 then 1 else 0)

theorem path_bound :
    (List.range 64).all (fun m => decide (pathDepth m ≤ 4)) = true := by decide

theorem paired_width (c : Nat) (hc : 1 ≤ c) :
    840 + 50 + c = 890 + c ∧
    2 + (c - 1) + 4 = 5 + c ∧
    17 - 12 + c = 5 + c := by omega

theorem singleton_width (c : Nat) :
    2 + (c + 11) + 4 = 17 + c := by omega

theorem dense_budget (c : Nat) (hc : 1 ≤ c) (hu : c ≤ 10) :
    34 * (853-c) + (841-c) + 17 * (41 + 3 * 42) =
      32682 - 35*c := by omega

#print axioms xor_interchange
#print axioms guarded_echo
#print axioms restore_guarded
#print axioms guarded_hmr
#print axioms parent_live
#print axioms dead_coefficient
#print axioms path_bound
#print axioms paired_width
#print axioms singleton_width
#print axioms dense_budget
end FixedHistoryMaskStream
