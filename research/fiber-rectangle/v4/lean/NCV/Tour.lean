import Mathlib.GroupTheory.Perm.Cycle.Basic
import Mathlib.Data.Finset.Powerset
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Fintype.Perm
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma

namespace NCV.Tour
open Equiv
abbrev State := Finset ℕ × Perm ℕ
abbrev Arc := ℕ × ℕ

def Good (S : Finset ℕ) (p : Perm ℕ) : Prop :=
  p.IsCycleOn (S : Set ℕ) ∧ ∀ i, i ∉ S → p i = i

def Valid (A M : Finset ℕ) (j : ℕ) (x : State) : Prop :=
  x.1 ⊆ A ∧ M ⊆ x.1 ∧ x.1.card = j ∧ Good x.1 x.2

def Hit (x : State) (e : Arc) : Prop := e.1 ∈ x.1 ∧ x.2 e.1 = e.2
instance (x : State) (e : Arc) : Decidable (Hit x e) := by unfold Hit; infer_instance

noncomputable def tours (A M : Finset ℕ) (j : ℕ) : Set State := {x | Valid A M j x}

end NCV.Tour
