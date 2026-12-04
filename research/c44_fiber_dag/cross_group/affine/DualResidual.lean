import Std

/-! Exact finite-dimensional dual residual certificate. Each component of a
Gram matrix can be flattened into an entry with target, model and witness.
The result is over exact rational data. Numerical accuracy of the screening
code's QR factorization is a separate property. -/
namespace C44.DualResidual

structure Entry where
  target : Rat
  model : Rat
  witness : Rat

def total (f : Entry → Rat) : List Entry → Rat
  | [] => 0
  | e :: es => f e + total f es

def residual (e : Entry) := e.target - e.model

theorem squared_nonnegative (x : Rat) : 0 ≤ x*x := by
  by_cases hx : 0 ≤ x
  · exact Rat.mul_nonneg hx hx
  · have hn : 0 ≤ -x := by grind
    have h := Rat.mul_nonneg hn hn
    grind

/-- Penalized dual lower bound. Any scalar and any model-orthogonal witness
give a valid bound; optimizing scalars only sharpens it. -/
theorem weak_duality (es : List Entry) (t : Rat)
    (annihilates : total (fun e => e.model*e.witness) es = 0) :
    2*t*total (fun e => e.target*e.witness) es
        -t*t*total (fun e => e.witness*e.witness) es
      ≤ total (fun e => residual e * residual e) es := by
  have expanded : ∀ xs : List Entry,
      0 ≤ total (fun e => residual e * residual e) xs -
        2*t*(total (fun e => e.target*e.witness) xs -
             total (fun e => e.model*e.witness) xs) +
        t*t*total (fun e => e.witness*e.witness) xs := by
    intro xs
    induction xs with
    | nil => simp only [total]; grind
    | cons x xs ih =>
      simp only [total]
      have sq := squared_nonnegative (residual x-t*x.witness)
      unfold residual at sq ⊢ ih
      grind
  have h := expanded es
  rw [annihilates] at h
  grind

end C44.DualResidual
#print axioms C44.DualResidual.weak_duality
