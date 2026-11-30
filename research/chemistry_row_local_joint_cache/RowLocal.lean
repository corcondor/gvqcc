import Std

namespace RowLocalJointCache

theorem shannon (f : Bool → Bool) (x : Bool) :
    f x = (f false ^^ (x && (f false ^^ f true))) := by
  cases x <;> cases h0 : f false <;> cases h1 : f true <;> decide

theorem observability (f : Bool → Bool) (x y : Bool) :
    f x = f y ↔ ((x ^^ y) && (f false ^^ f true)) = false := by
  cases x <;> cases y <;> cases h0 : f false <;> cases h1 : f true <;> decide

theorem support_restrict (l x : Bool) (h : (x && !l) = false) :
    x = (l && x) := by
  cases l <;> cases x <;> simp_all

theorem localized_difference (f g l : Bool) (h : ((f ^^ g) && !l) = false) :
    f = (g ^^ (l && (f ^^ g))) := by
  cases f <;> cases g <;> cases l <;> simp_all

theorem local_factor (a b d e l : Bool) :
    ((a ^^ (l && d)) && (b ^^ (l && e))) =
      ((a && b) ^^ (l && ((a && e) ^^ ((b && d) ^^ (d && e))))) := by
  cases a <;> cases b <;> cases d <;> cases e <;> cases l <;> decide

theorem cache_shear (a b c : Bool) :
    ((a && b) ^^ (a && c)) = (a && (b ^^ c)) := by
  cases a <;> cases b <;> cases c <;> decide

theorem symplectic_move (a b c d : Bool) :
    ((a && b) ^^ (c && d)) =
      (((a ^^ c) && b) ^^ (c && (b ^^ d))) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem cross_expansion (a b d e : Bool) :
    ((a ^^ d) && (b ^^ e)) =
      ((a && b) ^^ ((a && e) ^^ ((b && d) ^^ (d && e)))) := by
  cases a <;> cases b <;> cases d <;> cases e <;> decide

theorem diagonal_boolean (a : Bool) : (a && a) = a := by
  cases a <;> decide

theorem fanout_dirty (x y p : Bool) :
    ((y ^^ x) ^^ (x ^^ p)) = (y ^^ p) := by
  cases x <;> cases y <;> cases p <;> decide

theorem hmr_debt (a b m : Bool) :
    ((m && (a && b)) ^^ ((m && a) && b)) = false := by
  cases a <;> cases b <;> cases m <;> decide

theorem cost_target (removed added : Nat) (h : removed ≤ 3262) :
    3262 - removed + added ≤ 3260 ↔ added + 2 ≤ removed := by
  omega

#print axioms shannon
#print axioms observability
#print axioms support_restrict
#print axioms localized_difference
#print axioms local_factor
#print axioms cache_shear
#print axioms symplectic_move
#print axioms cross_expansion
#print axioms diagonal_boolean
#print axioms fanout_dirty
#print axioms hmr_debt
#print axioms cost_target
end RowLocalJointCache
