import Std
namespace Exact38Compact
theorem sentinel_left (x : Nat) : (min 0 x, max 0 x) = (0, x) := by simp
theorem sentinel_right (x : Nat) : (min x 0, max x 0) = (0, x) := by simp
theorem nonzero_filter (xs : List Nat) :
    (0 :: xs).filter (fun x => x != 0) = xs.filter (fun x => x != 0) := by simp
theorem pair_cse (a b c d : Bool) (h : d = (a ^^ b)) :
    ((a ^^ b) ^^ c) = (d ^^ c) := by rw [h]
theorem pair_cse_assoc (a b c : Bool) :
    ((a ^^ b) ^^ c) = (a ^^ (b ^^ c)) := by
  cases a <;> cases b <;> cases c <;> decide
theorem overwrite_dead (a b c : Bool) : (fun _ : Bool => c) (a ^^ b) = c := rfl
theorem hmr_adjoint (m x a b : Bool) :
    (m && (x ^^ (a && b))) = ((m && x) ^^ (m && a && b)) := by
  cases m <;> cases x <;> cases a <;> cases b <;> decide
#print axioms sentinel_left
#print axioms sentinel_right
#print axioms nonzero_filter
#print axioms pair_cse
#print axioms pair_cse_assoc
#print axioms overwrite_dead
#print axioms hmr_adjoint
end Exact38Compact
