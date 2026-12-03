import Std
set_option autoImplicit false
namespace LetterQuotient
def x (a b : Bool) : Bool := Bool.xor a b
theorem syzygy_left (a b : Bool) : ((a && b) && a) = (a && b) := by
  cases a <;> cases b <;> decide
theorem syzygy_right (a b : Bool) : ((a && b) && b) = (a && b) := by
  cases a <;> cases b <;> decide
theorem factor (a b c : Bool) : x (a && b) (a && c) = (a && x b c) := by
  cases a <;> cases b <;> cases c <;> decide
def parityA (q a b c d e : Bool) : Bool := x (x (x (x (x (x q a) b) c) d) e) true
def parityB (q a b c d e : Bool) : Bool := x (x (x (x (x (x c a) e) b) q) d) true
theorem parity_agree (q a b c d e : Bool) : parityA q a b c d e = parityB q a b c d e := by
  cases q <;> cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> decide
theorem double_phase (p m y t : Bool) : x (x p (m && t && y)) (m && y && t) = p := by
  cases p <;> cases m <;> cases y <;> cases t <;> decide
theorem physical_coin (q a b c d e p m y : Bool) :
    x (x p (m && parityA q a b c d e && y)) (m && y && parityB q a b c d e) = p := by
  rw [← parity_agree q a b c d e]
  exact double_phase p m y (parityA q a b c d e)
theorem clean_hmr_phase (p m : Bool) : x p (false && m) = p := by
  cases p <;> cases m <;> decide
def bit (b : Bool) : Nat := if b then 1 else 0
def flags (a b : Bool) : Bool × Bool × Bool := (!a && !b, a, b && !a)
theorem one_hot (a b : Bool) :
  bit (flags a b).1 + bit (flags a b).2.1 + bit (flags a b).2.2 = 1 := by
  cases a <;> cases b <;> decide
theorem ops : (496738842 - 489760683 : Nat) = 6978159 := by decide
theorem hmr : (80539 - 80535 : Nat) = 4 := by decide
theorem feedback_budget : (490832686 : Nat) < 499000000 := by decide
theorem feedback_paired_gain : (161847104 - 161846928 : Nat) = 176 := by decide
theorem feedback_native_gain : (647301118 - 647300832 : Nat) = 286 := by decide
#print axioms syzygy_left
#print axioms syzygy_right
#print axioms factor
#print axioms parity_agree
#print axioms physical_coin
#print axioms clean_hmr_phase
#print axioms one_hot
#print axioms ops
#print axioms hmr
#print axioms feedback_paired_gain
#print axioms feedback_native_gain
end LetterQuotient
