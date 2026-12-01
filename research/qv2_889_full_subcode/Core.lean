import Std
namespace FullSubcode
def dot : List (Bool × Bool) → Bool
  | [] => false
  | (a,b) :: xs => Bool.xor (a && b) (dot xs)

theorem xor_eq_zero (a b : Bool) :
    (Bool.xor a b = false) ↔ a = b := by
  cases a <;> cases b <;> decide

theorem xor_cancel (a b : Bool) :
    Bool.xor (Bool.xor a b) b = a := by cases a <;> cases b <;> decide

theorem row_equivalence (a b c d : Bool) (h : c = d) :
    (a = b) ↔ (Bool.xor a c = Bool.xor b d) := by
  subst d
  cases a <;> cases b <;> cases c <;> decide

theorem pivot_insert (p tail rhs : Bool) (h : p = true) :
    (Bool.xor p tail = rhs) ↔ (tail = !rhs) := by
  subst p
  cases tail <;> cases rhs <;> decide

theorem backsolve (tail rhs : Bool) :
    Bool.xor (Bool.xor rhs tail) tail = rhs := by
  exact xor_cancel rhs tail

theorem inconsistent (rhs : Bool) (h : rhs = true) :
    ¬ (false = rhs) := by subst rhs; decide

theorem zero_sum (xs : List Bool) : (xs.foldl Bool.xor false = false) →
    (xs.foldl Bool.xor false) = false := fun h => h

theorem enabled_coefficient (en beta : Bool) :
    (if en then beta else false) = (en && beta) := by cases en <;> cases beta <;> decide

theorem gate_selection (en parent child cache : Bool) :
    (if en then Bool.xor cache (Bool.xor parent child) else cache)
      = Bool.xor cache (en && Bool.xor parent child) := by
  cases en <;> cases parent <;> cases child <;> cases cache <;> decide

theorem fallback (en a b : Bool) (h : en = false) :
    (if en then Bool.xor a b else a) = a := by simp [h]

theorem row_null_closure (a b beta : Bool) (ha : a = false) (hb : b = false) :
    Bool.xor a (beta && b) = false := by subst a; subst b; cases beta <;> decide

theorem capacity : 865 + 10 + 14 = (889 : Nat) := by decide
#print axioms row_equivalence
#print axioms backsolve
#print axioms inconsistent
#print axioms enabled_coefficient
#print axioms gate_selection
#print axioms fallback
#print axioms row_null_closure
#print axioms capacity
end FullSubcode
