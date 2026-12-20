import NCV.TourFinite
import NCV.Contract

namespace NCV.Tour
open Equiv

/-- Count a finite set by partitioning it into equal-size fibers. -/
private theorem ncard_of_constant_fibers {α β : Type*} {s : Set α} {t : Finset β}
    {f : α → β} {k : ℕ} (hs : s.Finite) (hf : Set.MapsTo f s t)
    (hk : ∀ b ∈ t, {x | x ∈ s ∧ f x = b}.ncard = k) : s.ncard = t.card * k := by
  classical
  have hf' : Set.MapsTo f (hs.toFinset : Set α) t := by simpa using hf
  rw [Set.ncard_eq_toFinset_card s hs, Finset.card_eq_sum_card_fiberwise hf']
  calc
    _ = ∑ _b ∈ t, k := by
      refine Finset.sum_congr rfl fun b hb => ?_
      rw [← Set.ncard_coe_Finset, Finset.coe_filter]
      simp only [hs.mem_toFinset]
      exact hk b hb
    _ = _ := by simp

private theorem good_singleton (a : ℕ) : {p | Good {a} p} = {1} := by
  ext p
  change Good {a} p ↔ p = 1
  constructor
  · rintro ⟨hp, hfix⟩
    rw [Finset.coe_singleton, Perm.isCycleOn_singleton] at hp
    apply Equiv.ext
    intro i
    by_cases h : i = a
    · subst i; exact hp
    · exact hfix i (by simpa using h)
  · rintro rfl
    simp [Good]

/-- Root at a vertex `a` and partition by its successor `b`. Contracting
`a → b` gives a cycle on one fewer vertex for each possible successor. -/
theorem good_count (S : Finset ℕ) (n : ℕ) (hS : S.card = n + 1) : {p | Good S p}.ncard = n.factorial := by
  induction n generalizing S with
  | zero =>
    obtain ⟨a, rfl⟩ := Finset.card_eq_one.mp hS
    rw [good_singleton, Set.ncard_singleton, Nat.factorial_zero]
  | succ n ih =>
    have hn : 1 < S.card := by omega
    have hnt := Finset.nontrivial_coe.mpr (Finset.one_lt_card_iff_nontrivial.mp hn)
    obtain ⟨a, ha⟩ := Finset.card_pos.mp (show 0 < S.card by omega)
    have he : (S.erase a).card = n+1 := by rw [Finset.card_erase_of_mem ha, hS, Nat.add_sub_cancel]
    have hm : Set.MapsTo (fun p : Perm ℕ => p a) {p | Good S p} (S.erase a) := by
      intro p hp
      exact Finset.mem_erase.mpr ⟨hp.1.apply_ne hnt ha, hp.1.apply_mem_iff.mpr ha⟩
    rw [Nat.factorial_succ, ← he]
    refine ncard_of_constant_fibers (good_finite S) hm ?_
    intro b hb
    obtain ⟨hne, hbS⟩ := Finset.mem_erase.mp hb
    have h := good_bij S a b ha hbS hne.symm
    exact (Set.ncard_image_of_injOn h.injOn).symm.trans
      ((congrArg Set.ncard h.image_eq).trans (ih _ he))

/-- Fixing the optional vertices leaves exactly the cyclic permutations of their
union with the mandatory vertices. -/
private theorem tours_fiber (A M T : Finset ℕ) (j : ℕ) (hM : M ⊆ A)
    (hT : T ⊆ A \ M) (hd : Disjoint T M) (hc : (T ∪ M).card = j) :
    {x | x ∈ tours A M j ∧ x.1 \ M = T}.ncard = {p | Good (T ∪ M) p}.ncard := by
  have hu : T ∪ M ⊆ A := Finset.union_subset (hT.trans Finset.sdiff_subset) hM
  have hs : ∀ x : State, x ∈ tours A M j ∧ x.1 \ M = T → x.1 = T ∪ M := by
    rintro x ⟨hx, rfl⟩
    exact (Finset.sdiff_union_of_subset hx.2.1).symm
  apply Set.ncard_congr (fun x _ => x.2)
  · intro x hx
    change Good (T ∪ M) x.2
    rw [← hs x hx]
    exact hx.1.2.2.2
  · intro x y hx hy h
    exact Prod.ext ((hs x hx).trans (hs y hy).symm) h
  · intro p hp
    exact ⟨(T ∪ M, p), ⟨⟨hu, Finset.subset_union_right, hc, hp⟩,
      Finset.union_sdiff_cancel_right hd⟩, rfl⟩

/-- Choose the optional vertices, then choose a cyclic order on all `j` vertices. -/
theorem tours_count (A M : Finset ℕ) (j : ℕ) (hM : M ⊆ A) (hj : 1 ≤ j) :
    (tours A M j).ncard = (if M.card ≤ j then Nat.choose (A.card - M.card) (j - M.card) *
      (j - 1).factorial else 0) := by
  split_ifs with h
  · let t := (A \ M).powersetCard (j - M.card)
    have hm : Set.MapsTo (fun x : State => x.1 \ M) (tours A M j) t := by
      intro x hx
      apply Finset.mem_powersetCard.mpr
      exact ⟨Finset.sdiff_subset_sdiff hx.1 (Finset.Subset.refl _), by
        rw [Finset.card_sdiff hx.2.1, hx.2.2.1]⟩
    have ht : t.card = Nat.choose (A.card - M.card) (j - M.card) := by
      unfold t
      rw [Finset.card_powersetCard, Finset.card_sdiff hM]
    rw [← ht]
    refine ncard_of_constant_fibers (tours_finite A M j) hm ?_
    intro T hT
    obtain ⟨hsub, hcard⟩ := Finset.mem_powersetCard.mp hT
    have hd : Disjoint T M := Finset.disjoint_left.mpr fun _ ht' => (Finset.mem_sdiff.mp (hsub ht')).2
    have hc : (T ∪ M).card = j := by
      rw [Finset.card_union_of_disjoint hd, hcard, Nat.sub_add_cancel h]
    rw [tours_fiber A M T j hM hsub hd hc]
    exact good_count _ _ (hc.trans (Nat.sub_add_cancel hj).symm)
  · apply (Set.ncard_eq_zero (tours_finite A M j)).mpr
    apply Set.eq_empty_of_subset_empty
    intro x hx
    exact (h ((Finset.card_le_card hx.2.1).trans_eq hx.2.2.1)).elim

end NCV.Tour
