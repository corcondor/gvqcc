import Std
set_option autoImplicit false
namespace General895V20
def bx (a b : Bool) : Bool := Bool.xor a b
theorem guarded_dirty_echo (d g a t : Bool) :
    bx (bx t (d && a)) (bx d g && a) = bx t (g && a) := by
  cases d <;> cases g <;> cases a <;> cases t <;> decide
theorem shared_phase_repayment (p m a b c : Bool) :
    bx (bx (bx p (m && a && b)) (m && a && c)) (m && a && bx b c) = p := by
  cases p <;> cases m <;> cases a <;> cases b <;> cases c <;> decide
theorem stage_composition {A : Type} (f f' g g' p : A → A)
    (hf : ∀ x, f' x = f x) (hg : ∀ x, g' x = g x) (x : A) :
    g' (p (f' x)) = g (p (f x)) := by
  rw [hf x, hg (p (f x))]
theorem parent_twice_expected : 2 * (2647724 : Nat) + 164076 = 5459524 := by decide
theorem candidate_twice_expected : 2 * (2637784 : Nat) + 164076 = 5439644 := by decide
theorem exact_expected_saving : (5459524 : Nat) - 5439644 = 2 * 9940 := by decide
theorem width_bound : (840 : Nat) + 55 = 895 := by decide
#print axioms guarded_dirty_echo
#print axioms shared_phase_repayment
#print axioms stage_composition
#print axioms parent_twice_expected
#print axioms candidate_twice_expected
#print axioms exact_expected_saving
#print axioms width_bound
end General895V20
