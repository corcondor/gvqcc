import Std

namespace PairedLocatorWeight

/-- Relative trace, in a splitting field, is the parity sum of phase
contributions over the roots counted with their algebraic multiplicities.
This list model starts from that multiplicity representation; it is not
a proof of a matrix-triangularization theorem. -/
def phaseSum {F : Type} (f : F → Bool) : List F → Bool
  | [] => false
  | x :: xs => f x ^^ phaseSum f xs

theorem phaseSum_append {F : Type} (f : F → Bool) (xs ys : List F) :
    phaseSum f (xs ++ ys) = (phaseSum f xs ^^ phaseSum f ys) := by
  induction xs with
  | nil => simp [phaseSum]
  | cons x xs ih =>
    simp only [List.cons_append, phaseSum, ih]
    cases f x <;> cases phaseSum f xs <;> cases phaseSum f ys <;> decide

theorem zero_phaseSum {F : Type} (f : F → Bool) (xs : List F)
    (h : ∀ r ∈ xs, f r = false) : phaseSum f xs = false := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    have hx := h x (by simp)
    have ht : ∀ r ∈ xs, f r = false := by
      intro r hr
      exact h r (by simp [hr])
    simp [phaseSum, hx, ih ht]

/-- No inverse or factorization of the ghost G is needed to suppress
its root contributions, including repeated roots. -/
theorem ghost_zero {F : Type} (zero : F) (mul : F → F → F)
    (hm : ∀ a, mul zero a = zero)
    (G J H : F → F) (hH : ∀ r, H r = mul (G r) (J r))
    (r : F) (hg : G r = zero) : H r = zero := by
  rw [hH, hg, hm]

theorem remove_ghost_phase {F : Type} (zero : F) (mul : F → F → F)
    (hm : ∀ a, mul zero a = zero)
    (G J H Fmask : F → F) (trace : F → Bool)
    (hH : ∀ r, H r = mul (G r) (J r)) (hz : trace zero = false)
    (physical ghost : List F) (hg : ∀ r ∈ ghost, G r = zero) :
    phaseSum (fun r => trace (mul (H r) (Fmask r))) (physical ++ ghost) =
      phaseSum (fun r => trace (mul (H r) (Fmask r))) physical := by
  have h : ∀ r ∈ ghost, trace (mul (H r) (Fmask r)) = false := by
    intro r hr
    rw [ghost_zero zero mul hm G J H hH r (hg r hr), hm, hz]
  rw [phaseSum_append, zero_phaseSum _ _ h]
  cases phaseSum (fun r => trace (mul (H r) (Fmask r))) physical <;> decide

/-- Cross-multiplied differential identity:
H L' = H P' G + L J G', when L=G P and H=G J.
Derivative product rule is an explicit premise. -/
theorem differential_split {F : Type} (add mul : F → F → F)
    (ha : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (hc : ∀ a b, mul a b = mul b a)
    (hd : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (P G J Pp Gp : F) :
    mul (mul G J) (add (mul Pp G) (mul P Gp)) =
    add (mul (mul G J) (mul Pp G)) (mul (mul G P) (mul J Gp)) := by
  rw [hd]
  have h : mul (mul G J) (mul P Gp) = mul (mul G P) (mul J Gp) := by
    calc
      mul (mul G J) (mul P Gp) = mul G (mul J (mul P Gp)) := ha _ _ _
      _ = mul G (mul (mul J P) Gp) := by rw [ha J P Gp]
      _ = mul G (mul (mul P J) Gp) := by rw [hc J P]
      _ = mul G (mul P (mul J Gp)) := by rw [ha P J Gp]
      _ = mul (mul G P) (mul J Gp) := (ha _ _ _).symm
  rw [h]

/-- A nonzero constant term gives unique series coefficients at
each step, conditional on multiplication and additive cancellation. -/
theorem series_step_unique {F : Type} (add mul : F → F → F)
    (c a b s : F)
    (hm : ∀ x y, mul c x = mul c y → x = y)
    (ha : ∀ x y, add x s = add y s → x = y)
    (h : add (mul c a) s = add (mul c b) s) : a = b :=
  hm _ _ (ha _ _ h)

theorem scratch_account : (900 : Nat) - 2*420 = 60 ∧ 60-10=50 := by decide
theorem schoolbook_cost : (35 : Nat)*18 + (34*35)/2 + (4130-35)*35 = 144550 := by decide

#print axioms phaseSum_append
#print axioms zero_phaseSum
#print axioms ghost_zero
#print axioms remove_ghost_phase
#print axioms differential_split
#print axioms series_step_unique
#print axioms scratch_account
#print axioms schoolbook_cost
end PairedLocatorWeight
