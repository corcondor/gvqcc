import Std
set_option autoImplicit false
namespace BatchDebt
def x (a b : Bool) : Bool := Bool.xor a b
def par : List Bool → Bool
  | [] => false
  | a::as => x a (par as)
def debt : List (Bool × Bool) → Bool
  | [] => false
  | (m,p)::xs => x (m && p) (debt xs)
-- A zero high coin selects the shorter common prefix; a one high coin
-- selects the single chain that includes both lower terms and the top.
theorem split (m a b : Bool) :
    x (m && x a b) (!m && a) = x a (m && b) := by
  cases m <;> cases a <;> cases b <;> decide
theorem high (m p : Bool) (rest : List (Bool × Bool)) :
    debt ((m,p)::rest) =
      x (m && x p (debt rest)) (!m && debt rest) := by
  simp only [debt]
  generalize h : debt rest = r
  cases m <;> cases p <;> cases r <;> decide
theorem prefix_repay (a b m : Bool) :
    x (m && (a && b)) (m && a && b) = false := by
  cases a <;> cases b <;> cases m <;> decide
theorem share (a b c m n : Bool) :
    x (m && a && b) (n && a && b && c) =
      (a && b && x m (n && c)) := by
  cases a <;> cases b <;> cases c <;> cases m <;> cases n <;> decide
theorem exclusive (m n : Bool) :
    (m && !n && n) = false := by cases m <;> cases n <;> decide
#print axioms split
#print axioms high
#print axioms prefix_repay
#print axioms share
#print axioms exclusive
end BatchDebt
