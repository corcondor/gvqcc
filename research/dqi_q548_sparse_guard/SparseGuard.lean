import Std

namespace GVQCC.SparseGuard

/-- The actual zero-test on a word is not a zero-test on a larger state. -/
def wordZero (xs : List Bool) : Bool := xs.foldr (fun a v => !a && v) true

theorem zero_word_not_full : wordZero [false] = true ∧
    wordZero [false,true] = false := by decide

theorem and_flag_operand (x y : Bool) :
    ((!x && !y) && x) = false := by
  cases x <;> cases y <;> rfl

theorem and_flag_complement (x y : Bool) :
    ((!x && !y) && !x) = (!x && !y) := by
  cases x <;> cases y <;> rfl

theorem hmr_phase_bit (m a b : Bool) :
    ((m && (a && b)) ^^ (m && a && b)) = false := by
  cases m <;> cases a <;> cases b <;> rfl

/-- A recurrence row is an elementary shear and is its own inverse
    as long as the two predecessor coordinates stay unchanged. -/
def row (a b t : Bool) : Bool := t ^^ (a ^^ b)

theorem row_involutive (a b t : Bool) : row a b (row a b t) = t := by
  cases a <;> cases b <;> cases t <;> rfl

theorem row_zero_on_recurrence (a b : Bool) :
    row a b (a ^^ b) = false := by
  cases a <;> cases b <;> rfl

theorem inverse_composition {X : Type} (f g : X → X)
    (hf : ∀ x, f (f x) = x) (hg : ∀ x, g (g x) = x) (x : X) :
    f (g (g (f x))) = x := by rw [hg, hf]

theorem sparse_gate_count : (9951-8228)*2 = (3446 : Nat) := by decide

theorem guard_paid_count : (32-2)-(28-2) = (4 : Nat) := by decide

#print axioms zero_word_not_full
#print axioms and_flag_operand
#print axioms and_flag_complement
#print axioms hmr_phase_bit
#print axioms row_involutive
#print axioms row_zero_on_recurrence
#print axioms inverse_composition
#print axioms sparse_gate_count
#print axioms guard_paid_count
end GVQCC.SparseGuard
