import Std

namespace CircuitInterface

/-- A value map and its Boolean phase effect, for a fixed measurement history.
    This local model does not claim a semantics theorem for the KMB parser. -/
structure Block (A : Type) where
  value : A → A
  phase : A → Bool

def compose {A : Type} (f g : Block A) : Block A where
  value := fun x => g.value (f.value x)
  phase := fun x => f.phase x ^^ g.phase (f.value x)

theorem xor_transport_cancel (a b c : Bool) :
    ((a ^^ b) ^^ (b ^^ c)) = (a ^^ c) := by
  cases a <;> cases b <;> cases c <;> rfl

/-- A phase debt is evaluated in each block's actual boundary coordinates. -/
def transport {A : Type} (f : A → A) (debt : A → Bool) : Block A where
  value := f
  phase := fun x => debt x ^^ debt (f x)

theorem transport_compose {A : Type} (f g : A → A) (debt : A → Bool) (x : A) :
    (compose (transport f debt) (transport g debt)).phase x =
      (transport (g ∘ f) debt).phase x := by
  exact xor_transport_cancel (debt x) (debt (f x)) (debt (g (f x)))

def runValues {A : Type} : List (A → A) → A → A
  | [], x => x
  | f :: fs, x => runValues fs (f x)

def runPhase {A : Type} (debt : A → Bool) : List (A → A) → A → Bool
  | [], _ => false
  | f :: fs, x => (debt x ^^ debt (f x)) ^^ runPhase debt fs (f x)

theorem phase_telescope {A : Type} (debt : A → Bool) (fs : List (A → A)) (x : A) :
    runPhase debt fs x = (debt x ^^ debt (runValues fs x)) := by
  induction fs generalizing x with
  | nil => cases h : debt x <;> simp [runPhase, runValues, h]
  | cons f fs ih =>
    simp only [runPhase, runValues, ih]
    exact xor_transport_cancel (debt x) (debt (f x)) (debt (runValues fs (f x)))

/-- Replacing a boundary value requires transporting every observer along the
    inverse chart, even when the chart itself costs no paid quantum gates. -/
theorem observer_pullback {A : Type} (encode decode : A → A)
    (hinv : ∀ x, decode (encode x) = x) (observer : A → Bool) (x : A) :
    observer (decode (encode x)) = observer x := by
  rw [hinv]

theorem diagonal_adjoint {A : Type} (encode decode : A → A)
    (hinv : ∀ x, decode (encode x) = x) (observer : A → Bool) (x : A) :
    (decode (encode x), observer (decode (encode x))) = (x, observer x) := by
  rw [hinv]

/-- The systematic shear has no false zero on a nonzero exact payload when
    every recurrence residual coordinate is zero. -/
theorem systematic_exact_payload {A R : Type} (add : A → A → A)
    (zero : A) (rzero : R) (hash : R → A)
    (hhash : hash rzero = zero) (hadd : ∀ a, add a zero = a)
    (payload : A) (hne : payload ≠ zero) :
    add payload (hash rzero) ≠ zero := by
  simpa only [hhash, hadd] using hne

/-- A common suffix cannot distinguish two identical complete boundary states.
    The state must include all retained classical information and history. -/
theorem lost_information_obstruction {Input State Output : Type}
    (before : Input → State) (suffix : State → Output)
    (a b : Input) (collision : before a = before b) :
    suffix (before a) = suffix (before b) := by
  rw [collision]

theorem collision_prevents_both_correct {Input State Output : Type}
    (before : Input → State) (suffix : State → Output) (target : Input → Output)
    (a b : Input) (collision : before a = before b) (different : target a ≠ target b) :
    ¬ (suffix (before a) = target a ∧ suffix (before b) = target b) := by
  rintro ⟨ha, hb⟩
  apply different
  rw [← ha, ← hb, collision]

theorem early_phase_obstruction (p q : Bool) (different : p ≠ q) :
    ¬ ∃ early : Bool, (p ^^ early) = false ∧ (q ^^ early) = false := by
  rintro ⟨e, hp, hq⟩
  cases p <;> cases q <;> cases e <;> simp_all

/-- Integer guard accounting includes the exceptional predicate. It establishes
    only a local cost inequality, with no phase equivalence premise hidden. -/
theorem reserve_admission (regularGain exceptionalLoss : Nat)
    (hloss : exceptionalLoss ≤ 1) (hgain : 2 ≤ regularGain) :
    11 * exceptionalLoss + 11 ≤ 11 * regularGain := by omega

theorem guard_width_static : 317958 + (32 - 2) = (317988 : Nat) := by decide

#print axioms xor_transport_cancel
#print axioms transport_compose
#print axioms phase_telescope
#print axioms observer_pullback
#print axioms diagonal_adjoint
#print axioms systematic_exact_payload
#print axioms lost_information_obstruction
#print axioms collision_prevents_both_correct
#print axioms early_phase_obstruction
#print axioms reserve_admission
#print axioms guard_width_static

end CircuitInterface
