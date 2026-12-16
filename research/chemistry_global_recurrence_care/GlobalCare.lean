import Std
namespace GlobalCareTransport
def bx (a b : Bool) : Bool := !(a == b)
def parity (xs : List Bool) : Bool :=
  match xs with
  | [] => false
  | x :: ys => bx x (parity ys)
theorem transport_compose (s d e : Bool) :
    bx (bx s d) e = bx s (bx d e) := by
  cases s <;> cases d <;> cases e <;> decide
theorem transport_inverse (s d : Bool) :
    bx (bx s d) d = s := by
  cases s <;> cases d <;> decide
theorem care_pullback (p d h m : Bool) :
    bx p d = (h && m) ↔ d = bx p (h && m) := by
  cases p <;> cases d <;> cases h <;> cases m <;> decide
theorem masked_linearity (m a b : Bool) :
    (m && bx a b) = bx (m && a) (m && b) := by
  cases m <;> cases a <;> cases b <;> decide
theorem parity_zero (xs : List Bool) (h : ∀ x ∈ xs, x = false) :
    parity xs = false := by
  induction xs with
  | nil => rfl
  | cons x ys ih =>
    have hx : x = false := h x (by simp)
    have hy : ∀ y ∈ ys, y = false := by
      intro y hy
      exact h y (by simp [hy])
    simp [parity, hx, ih hy, bx]
theorem parity_witness (base : Bool) (xs : List Bool)
    (hb : base = true) (h : ∀ x ∈ xs, x = false) :
    bx base (parity xs) = true := by
  rw [hb, parity_zero xs h]
  decide
#print axioms transport_compose
#print axioms transport_inverse
#print axioms care_pullback
#print axioms masked_linearity
#print axioms parity_zero
#print axioms parity_witness
end GlobalCareTransport
