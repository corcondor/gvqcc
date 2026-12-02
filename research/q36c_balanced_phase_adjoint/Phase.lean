import Std
set_option autoImplicit false
namespace BalancedAdjoint

def bx (a b : Bool) : Bool := Bool.xor a b
def parity : List Bool → Bool
  | [] => false
  | a :: as => bx a (parity as)

theorem and_xor (a b c : Bool) :
    (a && bx b c) = bx (a && b) (a && c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem xor_and (a b c : Bool) :
    (bx a b && c) = bx (a && c) (b && c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem bx_assoc (a b c : Bool) :
    bx (bx a b) c = bx a (bx b c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem parity_append (xs ys : List Bool) :
    parity (xs ++ ys) = bx (parity xs) (parity ys) := by
  induction xs with
  | nil =>
    simp only [List.nil_append, parity]
    cases parity ys <;> decide
  | cons x xs ih =>
    simp only [List.cons_append, parity, ih]
    exact (bx_assoc x (parity xs) (parity ys)).symm

theorem parity_and (x : Bool) (ys : List Bool) :
    (x && parity ys) = parity (ys.map (fun y => x && y)) := by
  induction ys with
  | nil => cases x <;> decide
  | cons y ys ih =>
    simp only [parity, List.map_cons]
    rw [and_xor, ih]

-- An outer-product block of a binary matrix needs one CZ between linear
-- parity coordinates, rather than one phase gate per expanded bit pair.
theorem rank_one (xs ys : List Bool) :
    (parity xs && parity ys) =
      parity (xs.flatMap (fun x => ys.map (fun y => x && y))) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [parity, List.flatMap_cons, parity_append]
    rw [xor_and, parity_and, ih]

-- Each classical HMR mask can be moved through the sum of the two
-- contracted terms of one matrix entry.
theorem masked_entry (m a b c d : Bool) :
    (m && bx (a && b) (c && d)) =
      bx ((m && a) && b) ((m && c) && d) := by
  cases m <;> cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem exact_repayment (phase m v : Bool) :
    bx (bx phase (m && v)) (m && v) = phase := by
  cases phase <;> cases m <;> cases v <;> decide

#print axioms rank_one
#print axioms masked_entry
#print axioms exact_repayment
end BalancedAdjoint
