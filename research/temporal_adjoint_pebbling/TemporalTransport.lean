import Std
namespace TemporalTransport

def bx (a b : Bool) : Bool := Bool.xor a b

theorem xor_assoc (a b c : Bool) : bx a (bx b c) = bx (bx a b) c := by
  cases a <;> cases b <;> cases c <;> decide

theorem xor_twice (a b : Bool) : bx (bx a b) b = a := by
  cases a <;> cases b <;> decide

theorem and_xor (a b c : Bool) : (a && bx b c) = bx (a && b) (a && c) := by
  cases a <;> cases b <;> cases c <;> decide

def parity : List Bool → Bool
  | [] => false
  | a :: as => bx a (parity as)

theorem retained_factor (a : Bool) (bs : List Bool) :
    parity (bs.map (fun b => a && b)) = (a && parity bs) := by
  induction bs with
  | nil => cases a <;> rfl
  | cons b bs ih =>
    simp only [List.map_cons, parity, ih]
    exact (and_xor a b (parity bs)).symm

def bridge (g h b w : Bool) : Bool × Bool :=
  let v := bx w h
  (bx v h, g && (v && b))

theorem bridge_clean (g h b : Bool) :
    bridge g h b false = (false, g && (h && b)) := by
  cases g <;> cases h <;> cases b <;> decide

theorem bridge_dirty (g h b w : Bool) :
    bridge g h b w = (w, bx (g && (h && b)) (g && (w && b))) := by
  cases g <;> cases h <;> cases b <;> cases w <;> decide

structure Step (R Z : Type) where
  f : R → R
  instant : R → Bool
  pull : Z → Z
  source : Z → Bool

def forwardPhase {R Z : Type} (pair : Z → R → Bool) :
    List (Step R Z) → R → Z → Bool
  | [], r, z => pair z r
  | s :: ss, r, z => bx (s.instant r) (forwardPhase pair ss (s.f r) z)

def adjoint {R Z : Type} : List (Step R Z) → Z → Z
  | [], z => z
  | s :: ss, z => s.pull (adjoint ss z)

def sourceDebt {R Z : Type} : List (Step R Z) → Z → Bool
  | [], _ => false
  | s :: ss, z => bx (s.source (adjoint ss z)) (sourceDebt ss z)

def LocalLaw {R Z : Type} (pair : Z → R → Bool) (s : Step R Z) : Prop :=
  ∀ r z, bx (s.instant r) (pair z (s.f r)) = bx (pair (s.pull z) r) (s.source z)

theorem temporal_adjoint {R Z : Type} (pair : Z → R → Bool)
    (ss : List (Step R Z)) (h : ∀ s ∈ ss, LocalLaw pair s) (r : R) (z : Z) :
    forwardPhase pair ss r z = bx (pair (adjoint ss z) r) (sourceDebt ss z) := by
  induction ss generalizing r with
  | nil =>
    simp only [forwardPhase, adjoint, sourceDebt]
    cases pair z r <;> rfl
  | cons s ss ih =>
    have hs : LocalLaw pair s := h s (by simp)
    have ht : ∀ v ∈ ss, LocalLaw pair v := by
      intro v hv
      exact h v (by simp [hv])
    simp only [forwardPhase, adjoint, sourceDebt]
    rw [ih ht (s.f r)]
    rw [xor_assoc, hs r (adjoint ss z)]
    exact (xor_assoc _ _ _).symm

def scalar (a b u m : Bool) : Step Bool Bool :=
  ⟨fun r => bx (a && r) (b && u), fun r => m && r,
   fun z => bx m (a && z), fun z => z && (b && u)⟩

theorem scalar_law (a b u m : Bool) : LocalLaw (fun z r => z && r) (scalar a b u m) := by
  intro r z
  cases a <;> cases b <;> cases u <;> cases m <;> cases r <;> cases z <;> decide

theorem conditional_witness (g f replacement : Bool) (h : f = replacement) :
    (g && f) = (g && replacement) := by rw [h]

#print axioms xor_assoc
#print axioms xor_twice
#print axioms and_xor
#print axioms retained_factor
#print axioms bridge_clean
#print axioms bridge_dirty
#print axioms temporal_adjoint
#print axioms scalar_law
#print axioms conditional_witness
end TemporalTransport
