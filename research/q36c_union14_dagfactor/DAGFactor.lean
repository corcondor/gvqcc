import Std
set_option autoImplicit false
namespace DAGFactor

def x (a b : Bool) : Bool := Bool.xor a b
theorem assoc (a b c : Bool) : x (x a b) c = x a (x b c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem comm (a b : Bool) : x a b = x b a := by
  cases a <;> cases b <;> decide
theorem cancel (a b : Bool) : x a (x a b) = b := by
  cases a <;> cases b <;> decide
def parity : List Bool → Bool
  | [] => false
  | a :: l => x a (parity l)
theorem parity_append (l r : List Bool) :
    parity (l ++ r) = x (parity l) (parity r) := by
  induction l with
  | nil => cases h : parity r <;> simp [parity, x, h]
  | cons a l ih =>
    simp only [List.cons_append, parity]
    rw [ih, assoc]
theorem parity_pair (a b : Bool) (r : List Bool) :
    parity (a :: b :: r) = parity (x a b :: r) := by
  simp only [parity]
  rw [assoc]
theorem parity_swap (a b : Bool) (r : List Bool) :
    parity (a :: b :: r) = parity (b :: a :: r) := by
  rw [parity_pair, parity_pair, comm a b]
theorem parity_cancel (a : Bool) (r : List Bool) :
    parity (a :: a :: r) = parity r := by
  simp only [parity]
  exact cancel a (parity r)
theorem factoring_in_context (l r : List Bool) (a b : Bool) :
    parity (l ++ a :: b :: r) = parity (l ++ x a b :: r) := by
  rw [parity_append, parity_append, parity_pair]
theorem complement_transport (a b : Bool) :
    x (!a) b = !(x a b) := by
  cases a <;> cases b <;> decide
theorem and_congr (a b c d : Bool) (ha : a = c) (hb : b = d) :
    (a && b) = (c && d) := by
  rw [ha, hb]
theorem score_congr {I : Type} (f g : I → Bool) (w : I → Nat)
    (h : ∀ i, f i = g i) (l : List I) :
    (l.map (fun i => if f i then w i else 0)).sum =
    (l.map (fun i => if g i then w i else 0)).sum := by
  induction l with
  | nil => rfl
  | cons a l ih => simp [h a, ih]
theorem ops_delta : (494443791 - 493610553 : Nat) = 14 * 59517 := by decide
theorem budget : (493610553 : Nat) < 499000000 := by decide
#print axioms parity_append
#print axioms parity_pair
#print axioms parity_swap
#print axioms parity_cancel
#print axioms factoring_in_context
#print axioms complement_transport
#print axioms and_congr
#print axioms score_congr
#print axioms ops_delta
#print axioms budget
end DAGFactor
