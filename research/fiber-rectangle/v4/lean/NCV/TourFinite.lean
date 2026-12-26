import NCV.Tour
import Mathlib.Data.Set.Card

namespace NCV.Tour
open Equiv

/-- A good permutation is determined by its restriction to the given finite set. -/
theorem good_finite (S : Finset ℕ) : {p | Good S p}.Finite := by
  let restrict : {p // Good S p} → (S → S) := fun p i =>
    ⟨p.val i, p.property.1.apply_mem_iff.mpr i.property⟩
  apply Set.finite_coe_iff.mp
  apply Finite.of_injective restrict
  intro p q h
  apply Subtype.ext
  apply Equiv.ext
  intro i
  by_cases hi : i ∈ S
  · exact congrArg Subtype.val (congrFun h ⟨i, hi⟩)
  · exact (p.property.2 i hi).trans (q.property.2 i hi).symm

theorem tours_finite (A M : Finset ℕ) (j : ℕ) : (tours A M j).Finite := by
  have h : (⋃ S ∈ (A.powerset : Set (Finset ℕ)), Prod.mk S '' {p | Good S p}).Finite :=
    A.powerset.finite_toSet.biUnion fun S _ => (good_finite S).image _
  apply h.subset
  rintro ⟨S, p⟩ ⟨hS, _, _, hp⟩
  exact Set.mem_iUnion₂.mpr ⟨S, Finset.mem_powerset.mpr hS, p, hp, rfl⟩

end NCV.Tour
