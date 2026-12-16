import Std
import Std.Tactic

namespace GVQCC.JointOrbitGhost

/-- A two-point gain in regular support covers a possible change in
the extra weight-one guard. This is a guard-family theorem, not full
decoder equivalence. -/
theorem support_admission (n oldS newS oldExtra newExtra : Nat)
    (ho : oldS ≤ n) (hn : newS ≤ n)
    (hg : oldS + 2 ≤ newS)
    (he0 : oldExtra ≤ 1) (he1 : newExtra ≤ 1) :
    n - newS + newExtra + 1 ≤ n - oldS + oldExtra := by
  omega

theorem weighted_support_admission (n oldS newS oldExtra newExtra w : Nat)
    (ho : oldS ≤ n) (hn : newS ≤ n)
    (hg : oldS + 2 ≤ newS)
    (he0 : oldExtra ≤ 1) (he1 : newExtra ≤ 1) :
    w * (n - newS + newExtra + 1) ≤ w * (n - oldS + oldExtra) :=
  Nat.mul_le_mul_left w (support_admission n oldS newS oldExtra newExtra ho hn hg he0 he1)

theorem orbit_invariant (nu m : Bool) : (nu ^^ m) ^^ m = nu := by
  cases nu <;> cases m <;> rfl

theorem shear_inverse (x y : Bool) : (y ^^ x) ^^ x = y := by
  cases x <;> cases y <;> rfl

/-- Pointwise cancellation in the difference of two recurrence residuals.
The four field-linear coefficient maps are abstracted as their bit outputs. -/
theorem residual_difference (x y a b c d : Bool) :
    ((x ^^ a) ^^ b) ^^ ((y ^^ c) ^^ d) =
    ((x ^^ y) ^^ (a ^^ c)) ^^ (b ^^ d) := by
  cases x <;> cases y <;> cases a <;> cases b <;> cases c <;> cases d <;> rfl

theorem ghost_zero_residual (a b : Bool) :
    (a ^^ b) ^^ a ^^ b = false := by
  cases a <;> cases b <;> rfl

theorem pure_ghost_systematic (x : Bool) : x ^^ false = x := by
  cases x <;> rfl

theorem debt_distribute (p a b : Bool) :
    (p && (a ^^ b)) = ((p && a) ^^ (p && b)) := by
  cases p <;> cases a <;> cases b <;> rfl

/-- A product can be skipped only when its classical observer is zero.
Repay the remaining HMR debt using the recovered operands. -/
theorem skipped_observer_debt (a b l m : Bool) (h : l = false) :
    ((a && b) && l) ^^ ((a && b) && m) = (a && b && m) := by
  subst l
  cases a <;> cases b <;> cases m <;> rfl

theorem debt_repayment (p m phase : Bool) :
    (phase ^^ (p && m)) ^^ (p && m) = phase := by
  cases p <;> cases m <;> cases phase <;> rfl

#print axioms support_admission
#print axioms weighted_support_admission
#print axioms orbit_invariant
#print axioms shear_inverse
#print axioms residual_difference
#print axioms ghost_zero_residual
#print axioms pure_ghost_systematic
#print axioms debt_distribute
#print axioms skipped_observer_debt
#print axioms debt_repayment
end GVQCC.JointOrbitGhost
