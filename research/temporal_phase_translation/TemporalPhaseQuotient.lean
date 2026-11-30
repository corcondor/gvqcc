import Std
namespace TemporalPhaseQuotient

def delta {V : Type} (add : V → V → V) (f : V → Bool) (u x : V) : Bool :=
  Bool.xor (f (add x u)) (f x)

private theorem xor_interchange (a b c d : Bool) :
    Bool.xor (Bool.xor a b) (Bool.xor c d) =
      Bool.xor (Bool.xor a c) (Bool.xor b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem delta_xor {V : Type} (add : V → V → V) (f g : V → Bool) (u x : V) :
    delta add (fun z => Bool.xor (f z) (g z)) u x =
      Bool.xor (delta add f u x) (delta add g u x) := by
  exact xor_interchange (f (add x u)) (g (add x u)) (f x) (g x)

theorem invariant_add {V : Type} (add : V → V → V)
    (ha : ∀ x u v, add (add x u) v = add x (add u v))
    (f : V → Bool) (u v : V)
    (hu : ∀ x, f (add x u) = f x) (hv : ∀ x, f (add x v) = f x) :
    ∀ x, f (add x (add u v)) = f x := by
  intro x
  rw [← ha, hv, hu]

-- The quotient fiber condition is explicit. This proves descent, not the
-- existence or physical availability of the sampled helper subspace.
theorem constant_on_fibers {V W : Type} (add : V → V → V)
    (P : V → W) (K : V → Prop) (f : V → Bool)
    (hfib : ∀ x y, P x = P y → ∃ u, K u ∧ y = add x u)
    (hinv : ∀ u, K u → ∀ x, f (add x u) = f x) :
    ∀ x y, P x = P y → f y = f x := by
  intro x y h
  obtain ⟨u, hu, hxy⟩ := hfib x y h
  rw [hxy, hinv u hu x]

theorem quadratic_delta (a b u v : Bool) :
    Bool.xor ((Bool.xor a u) && (Bool.xor b v)) (a && b) =
      Bool.xor (Bool.xor (a && v) (b && u)) (u && v) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

-- For a completed, independently indexed HMR scope, the inverse phase lift
-- is the parity of its downstream correction. This is a coefficient law.
theorem phase_lift (q p m : Bool) (h : q = p) :
    Bool.xor (m && q) (m && p) = false := by
  rw [h]
  cases m <;> cases p <;> decide

theorem phase_lift_necessary (q p : Bool)
    (h : ∀ m : Bool, Bool.xor (m && q) (m && p) = false) : q = p := by
  have h1 := h true
  cases q <;> cases p <;> simp_all

theorem phase_lift_iff (q p : Bool) :
    (∀ m : Bool, Bool.xor (m && q) (m && p) = false) ↔ q = p := by
  constructor
  · exact phase_lift_necessary q p
  · intro h m
    exact phase_lift q p m h

#print axioms delta_xor
#print axioms invariant_add
#print axioms constant_on_fibers
#print axioms quadratic_delta
#print axioms phase_lift
#print axioms phase_lift_necessary
#print axioms phase_lift_iff
end TemporalPhaseQuotient
