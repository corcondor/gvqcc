import Std
set_option autoImplicit false
namespace MixedFrontier
def bx (a b : Bool) := Bool.xor a b
def par : List Bool → Bool
  | [] => false
  | a::as => bx a (par as)
theorem assoc (a b c : Bool) : bx (bx a b) c = bx a (bx b c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem append (xs ys : List Bool) : par (xs ++ ys) = bx (par xs) (par ys) := by
  induction xs with
  | nil => simp only [List.nil_append, par]; cases par ys <;> decide
  | cons x xs ih =>
    simp only [List.cons_append, par, ih]
    exact (assoc x (par xs) (par ys)).symm
theorem erase_mixed (v : Bool) (qs bs : List Bool) (h : v = bx (par qs) (par bs)) :
    bx (bx v (par qs)) (par bs) = false := by
  rw [h]
  cases par qs <;> cases par bs <;> decide
theorem phase_repay (m v p : Bool) : bx (bx p (m && v)) (m && v) = p := by
  cases m <;> cases v <;> cases p <;> decide
#print axioms erase_mixed
#print axioms phase_repay
end MixedFrontier
