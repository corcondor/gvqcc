import NCV.OrientationWalk

/-! Each simple cycle edge set has exactly two directed tours, related by inversion. -/
noncomputable section
namespace NCV.Tour
open NCV.Dimension NCV.Reduction Equiv SimpleGraph
variable {n j : ℕ} {x y : State}

/-- Reverse the orientation without choosing a starting point. -/
def revTour (x : State) : State := (x.1,x.2⁻¹)

@[simp] lemma revTour_revTour (x : State) : revTour (revTour x) = x := by
  simp [revTour]

lemma revTour_mem {A M : Finset ℕ} (hx : x ∈ tours A M j) : revTour x ∈ tours A M j := by
  refine ⟨hx.1,hx.2.1,hx.2.2.1,hx.2.2.2.1.inv,?_⟩
  intro i hi
  exact Perm.inv_eq_iff_eq.mpr (hx.2.2.2.2 i hi).symm

lemma hit_revTour {A M : Finset ℕ} (hx : x ∈ tours A M j) (a b : ℕ) :
    Hit (revTour x) (a,b) ↔ Hit x (b,a) := by
  change a ∈ x.1 ∧ x.2⁻¹ a = b ↔ b ∈ x.1 ∧ x.2 b = a
  rw [Perm.inv_eq_iff_eq]
  constructor
  · rintro ⟨ha,rfl⟩
    exact ⟨hx.2.2.2.1.apply_mem_iff.mp ha,rfl⟩
  · rintro ⟨hb,rfl⟩
    exact ⟨hx.2.2.2.1.apply_mem_iff.mpr hb,rfl⟩

lemma forget_revTour (hx : x ∈ tours (Finset.range n) ∅ j) :
    forget n (revTour x) = forget n x := by
  ext ⟨e,he⟩
  induction e using Sym2.inductionOn with
  | _ u v => rw [mem_forget, mem_forget, hit_revTour hx, hit_revTour hx, or_comm]

lemma revTour_ne (hj : 3 ≤ j) (hx : x ∈ tours (Finset.range n) ∅ j) : revTour x ≠ x := by
  have hc := hx.2.2.1
  obtain ⟨a,ha⟩ := Finset.card_pos.mp (by omega : 0 < x.1.card)
  intro he
  have : x.2⁻¹ a = x.2 a := congrArg (fun w : State => w.2 a) he
  exact tour_step2_ne hj hx ha (Perm.inv_eq_iff_eq.mp this).symm

private lemma step_dichotomy (hj : 3 ≤ j) (hx : x ∈ tours (Finset.range n) ∅ j)
    (he : forget n x = forget n y) {a : ℕ} (ha : a ∈ x.1) :
    Hit y (a, x.2 a) ∨ Hit y (x.2 a, a) := by
  let u : Fin n := ⟨a, Finset.mem_range.mp (hx.1 ha)⟩
  let v : Fin n := ⟨x.2 a, Finset.mem_range.mp (hx.1 (hx.2.2.2.1.apply_mem_iff.mpr ha))⟩
  have hadj : s(u,v) ∈ (K n).edgeSet := by
    rw [mem_edgeSet, top_adj]
    exact fun h => tour_step_ne hj hx ha (congrArg Fin.val h.symm)
  apply (mem_forget y u v hadj).mp
  rw [← he, mem_forget]
  exact .inl ⟨ha,rfl⟩

/-- Agreeing on a single directed edge determines the orientation everywhere. -/
private lemma eq_of_common_step (hj : 3 ≤ j) (hx : x ∈ tours (Finset.range n) ∅ j)
    (hy : y ∈ tours (Finset.range n) ∅ j) (he : forget n x = forget n y)
    {a : ℕ} (ha : a ∈ x.1) (hs : y.2 a = x.2 a) : y = x := by
  have hsub : x.1 ⊆ y.1 := by
    intro b hb
    rcases step_dichotomy hj hx he hb with ⟨h,_⟩ | ⟨h,h'⟩
    · exact h
    · change y.2 (x.2 b) = b at h'
      rw [← h']
      exact hy.2.2.2.1.apply_mem_iff.mpr h
  have hxy := Finset.eq_of_subset_of_card_le hsub (hy.2.2.1.trans hx.2.2.1.symm).le
  refine Prod.ext hxy.symm ?_
  ext b
  by_cases hb : b ∈ x.1
  · obtain ⟨k,hk,rfl⟩ := hx.2.2.2.1.exists_pow_eq ha hb
    clear hb hk
    induction k with
    | zero => simpa using hs
    | succ k ih =>
      have hmem := tour_pow_mem hx ha k
      -- Injectivity rules out turning back along the edge just used.
      rw [pow_succ', Perm.mul_apply]
      rcases step_dichotomy hj hx he (hx.2.2.2.1.apply_mem_iff.mpr hmem) with h | h
      · exact h.2
      · exact (tour_step2_ne hj hx hmem (y.2.injective (h.2.trans ih.symm))).elim
  · exact (hy.2.2.2.2 b (hxy ▸ hb)).trans (hx.2.2.2.2 b hb).symm

/-- Identifying the two orientations is the only loss of information. -/
theorem forget_eq_iff (hj : 3 ≤ j) (hx : x ∈ tours (Finset.range n) ∅ j)
    (hy : y ∈ tours (Finset.range n) ∅ j) :
    forget n y = forget n x ↔ y = x ∨ y = revTour x := by
  constructor
  · intro he
    have hc := hx.2.2.1
    obtain ⟨a,ha⟩ := Finset.card_pos.mp (by omega : 0 < x.1.card)
    rcases step_dichotomy hj hx he.symm ha with hs | hs
    · exact .inl (eq_of_common_step hj hx hy he.symm ha hs.2)
    · have hrev := eq_of_common_step hj hx (revTour_mem hy)
        (he.symm.trans (forget_revTour hy).symm) ha ((hit_revTour hy _ _).mpr hs).2
      exact .inr (by rw [← hrev,revTour_revTour])
  · rintro (rfl | rfl)
    · rfl
    · exact forget_revTour hx

/-- Every edge set of a length `j` simple cycle has a fiber of size two. -/
theorem card_forget_fiber (hj : 3 ≤ j) (T : Finset State)
    (hT : ∀ x, x ∈ T ↔ x ∈ tours (Finset.range n) ∅ j)
    {C : Finset (K n).edgeSet} (hC : C ∈ (cycles (K n)).filter (fun C => C.card = j)) :
    (T.filter (fun x => forget n x = C)).card = 2 := by
  classical
  obtain ⟨x,hx,rfl⟩ := exists_forget hC
  have hf : T.filter (fun y => forget n y = forget n x) = {x,revTour x} := by
    ext y
    rw [Finset.mem_filter, hT, Finset.mem_insert, Finset.mem_singleton]
    constructor
    · exact fun ⟨hy, he⟩ => (forget_eq_iff hj hx hy).mp he
    · rintro (rfl | rfl)
      · exact ⟨hx,rfl⟩
      · exact ⟨revTour_mem hx, forget_revTour hx⟩
  rw [hf, Finset.card_pair (revTour_ne hj hx).symm]

/-- Weighted sums over directed tours are twice the sums over actual undirected
cycle edge sets. No starting vertex multiplicity enters the formula. -/
theorem sum_forget (hj : 3 ≤ j) (T : Finset State)
    (hT : ∀ x, x ∈ T ↔ x ∈ tours (Finset.range n) ∅ j)
    (f : Finset (K n).edgeSet → ℝ) :
    (∑ x ∈ T, f (forget n x)) = 2 * ∑ C ∈ (cycles (K n)).filter (fun C => C.card = j), f C := by
  have hm : ∀ x ∈ T, forget n x ∈ (cycles (K n)).filter (fun C => C.card = j) :=
    fun x hx => forget_mem hj ((hT x).mp hx)
  rw [← Finset.sum_fiberwise_of_maps_to hm, Finset.mul_sum]
  refine Finset.sum_congr rfl ?_
  intro C hC
  calc
    _ = ∑ _x ∈ T.filter (fun x => forget n x = C), f C :=
      Finset.sum_congr rfl (fun _ hx => congrArg f (Finset.mem_filter.mp hx).2)
    _ = 2 * f C := by rw [Finset.sum_const, card_forget_fiber hj T hT hC, two_nsmul, two_mul]

end NCV.Tour
