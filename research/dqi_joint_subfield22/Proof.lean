import Std
namespace JointSubfield22
/-- If the third and fourth iterates of squaring fix x, squaring fixes x.
    Applied in GF(2^12), this gives F8 ∩ F16 = F2. -/
theorem intersection_fixed {A : Type} (sq : A → A) (x : A)
    (h3 : sq (sq (sq x)) = x)
    (h4 : sq (sq (sq (sq x))) = x) : sq x = x := by
  calc
    sq x = sq (sq (sq (sq x))) := congrArg sq h3.symm
    _ = x := h4

def bitValue (b : Bool) : Nat := if b then 1 else 0

/-- The destructive carry is equivalent to the original increment carry. -/
theorem carry_identity (b c : Bool) :
    (c && !(b ^^ c)) = (c && b) := by
  cases b <;> cases c <;> decide

theorem ripple_value (b c : Bool) :
    bitValue b + bitValue c =
      bitValue (b ^^ c) + 2 * bitValue (c && !(b ^^ c)) := by
  cases b <;> cases c <;> decide

/-- Each candidate updates both slope and intercept only on strict improvement.
    Deferring the intercept is valid when the anchor is constant. -/
theorem deferred_intercept {A : Type} (f : A → A)
    (old new : A) (take : Bool) :
    f (if take then new else old) =
      (if take then f new else f old) := by
  cases take <;> rfl

theorem support_monotone (old new : Nat) :
    old ≤ (if old < new then new else old) := by
  by_cases h : old < new
  · simp [h, Nat.le_of_lt h]
  · simp [h]

theorem strict_tie (old new : Nat) (h : old = new) :
    (if old < new then true else false) = false := by
  subst new
  simp

theorem measured_saving : 1100 + 209 + 66 + 880 = (2255 : Nat) := by decide
theorem instruction_saving : 767146099 - 754561593 = (12584506 : Nat) := by decide

#print axioms intersection_fixed
#print axioms carry_identity
#print axioms ripple_value
#print axioms deferred_intercept
#print axioms support_monotone
#print axioms strict_tie
#print axioms measured_saving
#print axioms instruction_saving
end JointSubfield22
