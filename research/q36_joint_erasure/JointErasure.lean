import Lean
set_option autoImplicit false
namespace JointErasure

-- Four equiprobable measurement branches. All costs are scaled integers.
-- Saving from fixing both bits is not generally additive.
def marginalA (a b c d : Int) : Int := c + d - a - b
def marginalB (a b c d : Int) : Int := b + d - a - c
def interaction (a b c d : Int) : Int := b + c - a - d
def jointSaving (a b c d : Int) : Int := b + c + d - 3*a

theorem joint_cost (a b c d : Int) :
    jointSaving a b c d =
      marginalA a b c d + marginalB a b c d + interaction a b c d := by
  unfold jointSaving marginalA marginalB interaction
  omega

theorem two_erase_profitable (a b c d cost : Int)
    (h : 4 * cost < jointSaving a b c d) :
    4 * (a + cost) < a + b + c + d := by
  unfold jointSaving at h
  omega

theorem measured_zero_phase (p : Bool) :
    (false && p) = false := by cases p <;> decide

theorem measured_one_phase (p : Bool) :
    (true && p) = p := by cases p <;> decide

theorem coherent_erase (p a b l : Bool)
    (h : p = ((a && b) != l)) :
    ((p != (a && b)) != l) = false := by
  cases a <;> cases b <;> cases l <;> cases p <;> simp_all

theorem exact_budget : (29 : Nat) > 3 * 8 ∧ (25 : Nat) > 3 * 8 := by decide

#print axioms joint_cost
#print axioms two_erase_profitable
#print axioms measured_zero_phase
#print axioms measured_one_phase
#print axioms coherent_erase
#print axioms exact_budget
end JointErasure
