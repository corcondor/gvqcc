import Std
namespace DegreeNullspace
def bx (a b : Bool) := Bool.xor a b
def parity : List Bool → Bool
  | [] => false
  | x :: xs => bx x (parity xs)
def variation (r x : Bool) := bx r x
theorem variation_linear (r s x y : Bool) :
    variation (bx r s) (bx x y) =
      bx (variation r x) (variation s y) := by
  cases r <;> cases s <;> cases x <;> cases y <;> decide
theorem zero_variation (r x : Bool) (h : variation r x = false) : x = r := by
  cases r <;> cases x <;> simp_all [variation, bx]
theorem guard_parity (m : Bool) (xs : List Bool) :
    parity (xs.map (fun x => m && x)) = (m && parity xs) := by
  induction xs with
  | nil => cases m <;> rfl
  | cons a xs ih =>
    simp only [List.map_cons, parity, ih]
    cases m <;> cases a <;> cases parity xs <;> decide
theorem dirty_phase (m a b t r : Bool) :
    bx (m && ((bx t (m && (a && b))) && r)) (m && (t && r)) =
      (m && ((a && b) && r)) := by
  cases m <;> cases a <;> cases b <;> cases t <;> cases r <;> decide
#print axioms variation_linear
#print axioms zero_variation
#print axioms guard_parity
#print axioms dirty_phase
end DegreeNullspace
