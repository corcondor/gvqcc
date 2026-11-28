import Std
namespace Sparse24Global30

/-- Reserve one exceptional guard relative to the original incumbent,
not relative to every intermediate accepted candidate. -/
def choose (orig best cand : Nat) : Nat :=
  if max (orig + 1) best < cand then cand else best

theorem threshold_iff (orig best cand : Nat) :
    max (orig + 1) best < cand ↔ orig + 2 ≤ cand ∧ best < cand := by
  omega

theorem choose_monotone (orig best cand : Nat) :
    best ≤ choose orig best cand := by
  unfold choose
  split <;> omega

theorem choose_reserve (orig best cand : Nat)
    (h : best = orig ∨ orig + 2 ≤ best) :
    choose orig best cand = orig ∨ orig + 2 ≤ choose orig best cand := by
  unfold choose
  split <;> omega

theorem choose_covers (orig best cand : Nat) (hc : orig + 2 ≤ cand) :
    cand ≤ choose orig best cand := by
  unfold choose
  split <;> omega

theorem all_anchors_reserve (orig best : Nat) (xs : List Nat)
    (h : best = orig ∨ orig + 2 ≤ best) :
    xs.foldl (choose orig) best = orig ∨
      orig + 2 ≤ xs.foldl (choose orig) best := by
  induction xs generalizing best with
  | nil => exact h
  | cons c cs ih =>
    exact ih (choose orig best c) (choose_reserve orig best c h)

/-- Bound for the regular guards plus one exceptional guard, each weight 11.
Does not assume that a gauge change leaves all other phase semantics invariant. -/
theorem guard_budget (n old new eOld eNew : Nat)
    (hOld : old ≤ n) (hNew : new ≤ n)
    (heOld : eOld ≤ 1) (heNew : eNew ≤ 1)
    (hGain : old + 2 ≤ new) :
    11 * (n-new) + 11 * eNew + 11 ≤ 11 * (n-old) + 11 * eOld := by
  omega

/-- An unconditional overwrite kills the incoming bit regardless of the
earlier private update. The full compiler also joins branch liveness. -/
theorem dead_update_before_overwrite (a u v : Bool) :
    (fun _ : Bool => v) (a ^^ u) = v := rfl

#print axioms threshold_iff
#print axioms choose_monotone
#print axioms choose_reserve
#print axioms choose_covers
#print axioms all_anchors_reserve
#print axioms guard_budget
#print axioms dead_update_before_overwrite
end Sparse24Global30
