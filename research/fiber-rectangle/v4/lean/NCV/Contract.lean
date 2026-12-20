import NCV.Tour

namespace NCV.Tour
open Equiv

def cut (a b : ℕ) (x : State) : State := (x.1.erase a, Equiv.swap a b * x.2)

def glue (a b : ℕ) (x : State) : State := (insert a x.1, Equiv.swap a b * x.2)

private theorem good_of_reach {S : Finset ℕ} {p : Perm ℕ} {b : ℕ}
    (hfix : ∀ i, i ∉ S → p i = i) (h : ∀ i ∈ S, p.SameCycle b i) : Good S p := by
  refine ⟨⟨⟨?_, p.injective.injOn, ?_⟩,
    fun x hx y hy => (h x hx).symm.trans (h y hy)⟩, hfix⟩
  · intro i hi
    by_contra hpi
    exact hpi ((p.injective (hfix _ hpi)).symm ▸ hi)
  · intro i hi
    obtain ⟨x, rfl⟩ := p.surjective i
    refine ⟨x, ?_, rfl⟩
    by_contra hx
    exact hx (hfix _ hx ▸ hi)

/-- Swapping the outputs `a` and `b` preserves reachability from `b`, except
possibly at `a` itself, if `a` was fixed or mapped to `b`. -/
private theorem swap_reach {S : Finset ℕ} {p : Perm ℕ} {a b x : ℕ} (hp : Good S p)
    (hb : b ∈ S) (hpa : p a = a ∨ p a = b) (hx : x ∈ S) :
    x = a ∨ (swap a b * p).SameCycle b x := by
  obtain ⟨n, -, rfl⟩ := hp.1.exists_pow_eq hb hx
  clear hx
  induction n with
  | zero => exact Or.inr Perm.SameCycle.rfl
  | succ n ih =>
    rw [pow_succ', Perm.mul_apply]
    by_cases ha : p ((p ^ n) b) = a
    · exact Or.inl ha
    by_cases h : p ((p ^ n) b) = b
    · rw [h]; exact Or.inr Perm.SameCycle.rfl
    rcases ih with heq | hr
    · rw [heq] at ha h
      exact (hpa.elim ha h).elim
    · have hstep := hr.apply_right
      rw [Perm.mul_apply, swap_apply_of_ne_of_ne ha h] at hstep
      exact Or.inr hstep

private theorem good_cut {S : Finset ℕ} {a b : ℕ} {p : Perm ℕ} (hb : b ∈ S)
    (hp : Good S p) (hpa : p a = b) : Good (S.erase a) (swap a b * p) := by
  apply good_of_reach (b := b)
  · intro i hi
    rw [Perm.mul_apply]
    by_cases h : i = a
    · rw [h, hpa, swap_apply_right]
    have hiS : i ∉ S := fun hS => hi (Finset.mem_erase.mpr ⟨h, hS⟩)
    rw [hp.2 _ hiS, swap_apply_of_ne_of_ne h (fun he => hiS (he.symm ▸ hb))]
  · intro i hi
    obtain ⟨hia, hiS⟩ := Finset.mem_erase.mp hi
    exact (swap_reach hp hb (Or.inr hpa) hiS).resolve_left hia

private theorem good_glue {S : Finset ℕ} {a b : ℕ} {p : Perm ℕ} (ha : a ∈ S)
    (hb : b ∈ S) (hne : a ≠ b) (hp : Good (S.erase a) p) :
    Good S (swap a b * p) ∧ (swap a b * p) a = b := by
  have hpa : p a = a := hp.2 _ (Finset.not_mem_erase _ _)
  have hab : (swap a b * p) a = b := by rw [Perm.mul_apply, hpa, swap_apply_left]
  refine ⟨good_of_reach (b := b) ?_ ?_, hab⟩
  · intro i hi
    rw [Perm.mul_apply, hp.2 _ (fun h => hi (Finset.mem_of_mem_erase h)),
      swap_apply_of_ne_of_ne (fun he : i = a => hi (he.symm ▸ ha)) (fun he : i = b => hi (he.symm ▸ hb))]
  · intro i hi
    by_cases h : i = a
    · rw [h, ← Perm.sameCycle_apply_right, hab]
    · exact (swap_reach hp (Finset.mem_erase.mpr ⟨hne.symm, hb⟩) (Or.inl hpa)
        (Finset.mem_erase.mpr ⟨h, hi⟩)).resolve_left h

theorem good_bij (S : Finset ℕ) (a b : ℕ) (ha : a ∈ S) (hb : b ∈ S) (hne : a ≠ b) :
    Set.BijOn (fun p : Equiv.Perm ℕ => Equiv.swap a b * p)
      {p | Good S p ∧ p a = b} {p | Good (S.erase a) p} := by
  refine ⟨fun _ hp => good_cut hb hp.1 hp.2, fun _ _ _ _ heq => mul_left_cancel heq, ?_⟩
  intro p hp
  exact ⟨swap a b * p, good_glue ha hb hne hp, swap_mul_self_mul _ _ _⟩

theorem glue_cut (a b : ℕ) (x : State) (ha : a ∈ x.1) : glue a b (cut a b x) = x := by
  simp only [glue, cut, Finset.insert_erase ha, swap_mul_self_mul]

theorem cut_glue (a b : ℕ) (x : State) (ha : a ∉ x.1) : cut a b (glue a b x) = x := by
  simp only [glue, cut, Finset.erase_insert ha, swap_mul_self_mul]

-- Retain `hb` for the symmetric endpoint assumptions of the contraction interface.
-- Any witness on either side already forces b ∈ A.
set_option linter.unusedVariables false in
theorem contract_bij (A M : Finset ℕ) (j a b : ℕ) (ha : a ∈ A) (hb : b ∈ A)
    (hne : a ≠ b) (hj : 2 ≤ j) :
    Set.BijOn (cut a b) {x | Valid A M j x ∧ Hit x (a,b)}
      (tours (A.erase a) (insert b (M.erase a)) (j-1)) := by
  refine Set.InvOn.bijOn (f' := glue a b) ⟨fun x hx => glue_cut a b x hx.2.1, ?_⟩ ?_ ?_
  · intro x hx
    exact cut_glue a b x (fun h => Finset.not_mem_erase _ _ (hx.1 h))
  · rintro x ⟨⟨hA, hM, hc, hp⟩, hax, hab⟩
    change a ∈ x.1 at hax
    change x.2 a = b at hab
    have hbx : b ∈ x.1 := hab ▸ hp.1.1.mapsTo hax
    exact ⟨Finset.erase_subset_erase _ hA,
      Finset.insert_subset (Finset.mem_erase.mpr ⟨hne.symm, hbx⟩) (Finset.erase_subset_erase _ hM),
      (Finset.card_erase_of_mem hax).trans (congrArg (· - 1) hc), good_cut hbx hp hab⟩
  · rintro x ⟨hA, hM, hc, hp⟩
    have hax : a ∉ x.1 := fun h => Finset.not_mem_erase _ _ (hA h)
    obtain ⟨hbx, hM'⟩ := Finset.insert_subset_iff.mp hM
    have hai : a ∈ insert a x.1 := Finset.mem_insert_self _ _
    have hbi : b ∈ insert a x.1 := Finset.mem_insert_of_mem hbx
    obtain ⟨hg, hab⟩ := good_glue hai hbi hne (p := x.2) (by rwa [Finset.erase_insert hax])
    refine ⟨⟨Finset.insert_subset ha (hA.trans (Finset.erase_subset _ _)),
      (Finset.insert_erase_subset a M).trans (Finset.insert_subset_insert a hM'), ?_, hg⟩,
      hai, hab⟩
    change (insert a x.1 : Finset ℕ).card = j
    rw [Finset.card_insert_of_not_mem hax, hc]
    omega

end NCV.Tour
