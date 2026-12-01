import Std
namespace CofactorPhase
def bx (a b : Bool) := Bool.xor a b
def parity : List Bool → Bool
  | [] => false
  | x :: xs => bx x (parity xs)
theorem and_xor (m a b : Bool) : (m && bx a b) = bx (m && a) (m && b) := by
  cases m <;> cases a <;> cases b <;> decide
theorem cofactor (g f0 f1 : Bool) :
    (if g then f1 else f0) = bx f0 (g && bx f0 f1) := by
  cases g <;> cases f0 <;> cases f1 <;> decide
theorem guarded_cubic (m a b c : Bool) :
    (m && ((a && b) && c)) = ((m && a) && (b && c)) := by
  cases m <;> cases a <;> cases b <;> cases c <;> decide
theorem guard_parity (m : Bool) (xs : List Bool) :
    parity (xs.map (fun x => m && x)) = (m && parity xs) := by
  induction xs with
  | nil => cases m <;> rfl
  | cons x xs ih =>
    simp only [List.map_cons, parity, ih]
    exact (and_xor m x (parity xs)).symm
theorem correct (parent child m : Bool) (xs : List Bool)
    (h : bx parent child = (m && parity xs)) :
    bx child (parity (xs.map (fun x => m && x))) = parent := by
  rw [guard_parity, ← h]
  cases parent <;> cases child <;> decide
#print axioms and_xor
#print axioms cofactor
#print axioms guarded_cubic
#print axioms guard_parity
#print axioms correct
end CofactorPhase
