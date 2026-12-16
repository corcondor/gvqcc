import Std

namespace PureAddress

-- The target register is never read by the nonlinear dataflow, except for
-- the reversible fanout sandwich. These are local laws, not a KMB parser.
theorem xor_assoc (a b c : Bool) : ((a ^^ b) ^^ c) = (a ^^ (b ^^ c)) := by
  cases a <;> cases b <;> cases c <;> decide

theorem fanout_dirty (x y p : Bool) : ((y ^^ x) ^^ (x ^^ p)) = (y ^^ p) := by
  cases x <;> cases y <;> cases p <;> decide

theorem hmr_repay (u v m : Bool) :
    ((m && (u && v)) ^^ (m && u && v)) = false := by
  cases u <;> cases v <;> cases m <;> decide

theorem polar_factor (u v : Bool) : (u && v) = ((u && (u ^^ v)) ^^ u) := by
  cases u <;> cases v <;> decide

theorem shared_factor (a b c : Bool) : ((a && b) ^^ (a && c)) = (a && (b ^^ c)) := by
  cases a <;> cases b <;> cases c <;> decide

def accumulate : List Bool → Bool → Bool
  | [], x => x
  | p :: ps, x => accumulate ps (x ^^ p)

def sum : List Bool → Bool
  | [] => false
  | p :: ps => p ^^ sum ps

theorem arbitrary_target (ps : List Bool) (x : Bool) :
    accumulate ps x = (x ^^ sum ps) := by
  induction ps generalizing x with
  | nil => cases x <;> rfl
  | cons p ps ih =>
    simp only [accumulate, sum, ih]
    exact xor_assoc x p (sum ps)

theorem involution (ps : List Bool) (x : Bool) :
    accumulate ps (accumulate ps x) = x := by
  rw [arbitrary_target, arbitrary_target]
  generalize sum ps = s
  cases x <;> cases s <;> decide

theorem strict_moment_budget (n : Nat) : 207340 + n < 316000 ↔ n < 108660 := by omega

theorem strict_magnitude_budget (n : Nat) : 232977 + n < 316000 ↔ n < 83023 := by omega

#print axioms xor_assoc
#print axioms fanout_dirty
#print axioms hmr_repay
#print axioms polar_factor
#print axioms shared_factor
#print axioms arbitrary_target
#print axioms involution
#print axioms strict_moment_budget
#print axioms strict_magnitude_budget
end PureAddress
