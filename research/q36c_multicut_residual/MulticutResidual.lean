import Std
namespace MulticutResidual
def parity : List Bool → Bool
  | [] => false
  | x :: xs => Bool.xor x (parity xs)
theorem guard_parity (m : Bool) (xs : List Bool) :
    parity (xs.map (fun x => m && x)) = (m && parity xs) := by
  induction xs with
  | nil => cases m <;> rfl
  | cons x xs ih =>
    simp only [List.map_cons, parity, ih]
    cases m <;> cases x <;> cases parity xs <;> decide
theorem residual_repair (parent child m : Bool) (xs : List Bool)
    (h : Bool.xor parent child = (m && parity xs)) :
    Bool.xor child (parity (xs.map (fun x => m && x))) = parent := by
  rw [guard_parity]
  rw [← h]
  cases parent <;> cases child <;> decide
#print axioms guard_parity
#print axioms residual_repair
end MulticutResidual
