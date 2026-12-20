import Mathlib.Combinatorics.SimpleGraph.Path
import Mathlib.Data.Fintype.Pi
import Mathlib.Data.Fintype.Powerset
import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.AffineSpace.AffineSubspace.Basic
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Theorem 16: dimension of the negative cycle vectors

First work with any family `F` of distinct nonempty edge sets. A signing is a
Boolean function on edges, with `true` meaning negative. Summing over the whole
Boolean cube isolates each coordinate (`extract_coordinate`). Finally take the
edge sets of all `IsCycle` walks in a simple graph, using only actual edges as
the domain of the signings. No choice of orientation or starting point is counted.
-/

noncomputable section

namespace NCV.Dimension

variable {E : Type*}

/-- The sign of an edge set is the product of its edge signs. -/
def character (C : Finset E) (σ : E → Bool) : ℝ :=
  ∏ e ∈ C, if σ e then (-1 : ℝ) else 1

lemma character_mul_self (C : Finset E) (σ : E → Bool) :
    character C σ * character C σ = 1 := by
  unfold character
  rw [← Finset.prod_mul_distrib]
  apply Finset.prod_eq_one
  intro e _
  cases σ e <;> simp

/-- The coordinate set, omitting all lengths that do not occur. -/
def lengths (F : Finset (Finset E)) : Finset ℕ := F.image Finset.card

/-- Actual counts (cast to the reals), rather than a Fourier formula for counts. -/
def negativeVector (F : Finset (Finset E)) (σ : E → Bool) (j : ↥(lengths F)) : ℝ :=
  (((F.filter fun D => D.card = j.val).filter fun D => character D σ = -1).card : ℝ)

theorem negativeVector_all_positive (F : Finset (Finset E)) :
    negativeVector F (fun _ => false) = 0 := by
  funext j
  simp [negativeVector, character, show (1 : ℝ) ≠ -1 by norm_num]

variable [DecidableEq E]

private def flipAt (e : E) (σ : E → Bool) : E → Bool :=
  fun f => if e = f then !(σ f) else σ f

private lemma character_flipAt (C : Finset E) (e : E) (σ : E → Bool) :
    character C (flipAt e σ) = (if e ∈ C then -1 else 1) * character C σ := by
  have h (f : E) : (if flipAt e σ f then (-1 : ℝ) else 1) =
      (if e = f then -1 else 1) * (if σ f then -1 else 1) := by
    by_cases he : e = f
    · subst f
      cases hσ : σ e <;> simp [flipAt, hσ]
    · simp [flipAt, he]
  simp only [character, h, Finset.prod_mul_distrib, Finset.prod_ite_eq]

variable [Fintype E]

private lemma sum_flipAt (e : E) (f : (E → Bool) → ℝ)
    (hf : ∀ σ, f (flipAt e σ) = -f σ) : (∑ σ, f σ) = 0 := by
  have hi : Function.Involutive (flipAt e) := by
    intro σ
    funext a
    by_cases h : e = a <;> simp [flipAt, h]
  have hs := hi.bijective.sum_comp f
  simp only [hf, Finset.sum_neg_distrib] at hs
  exact CharZero.neg_eq_self_iff.mp hs

lemma sum_character {C : Finset E} (hC : C.Nonempty) :
    (∑ σ, character C σ) = 0 := by
  obtain ⟨e, he⟩ := hC
  apply sum_flipAt e
  intro σ
  simp [character_flipAt, he]

/-- Orthogonality over all signings, without normalization. -/
theorem sum_character_mul (C D : Finset E) :
    (∑ σ, character C σ * character D σ) =
      if C = D then (Fintype.card (E → Bool) : ℝ) else 0 := by
  by_cases hCD : C = D
  · subst D
    simp [character_mul_self]
  rw [if_neg hCD]
  have hd : ∃ e, ¬(e ∈ C ↔ e ∈ D) := by
    by_contra! h
    exact hCD (Finset.ext h)
  obtain ⟨e, he⟩ := hd
  apply sum_flipAt e
  intro σ
  by_cases h : e ∈ C
  · have h' : e ∉ D := fun hD => he (iff_of_true h hD)
    simp [character_flipAt, h, h']
  · have h' : e ∈ D := by
      by_contra hD
      exact he (iff_of_false h hD)
    simp [character_flipAt, h, h']

omit [DecidableEq E] [Fintype E] in
private lemma weighted_count (F : Finset (Finset E)) (C : Finset E)
    (σ : E → Bool) (j : ↥(lengths F)) :
    (-2 * character C σ) * negativeVector F σ j =
      ∑ D ∈ F.filter (fun D => D.card = j.val),
        (character C σ * character D σ - character C σ) := by
  rw [negativeVector, Finset.natCast_card_filter, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro D _
  rcases mul_self_eq_one_iff.mp (character_mul_self D σ) with h | h <;>
    norm_num [h]
  ring

/-- Choose any member `C` of length `j`. The linear combination below is the
`j`-th standard basis vector, with coefficients `-2 χ_C(σ) / #signings`. -/
theorem extract_coordinate (F : Finset (Finset E)) (j : ↥(lengths F))
    {C : Finset E} (hC : C ∈ F) (hne : C.Nonempty) (hj : C.card = j.val) :
    (Fintype.card (E → Bool) : ℝ)⁻¹ •
      (∑ σ, (-2 * character C σ) • negativeVector F σ) =
        (fun k => if j = k then (1 : ℝ) else 0) := by
  funext k
  simp only [Pi.smul_apply, Finset.sum_apply, smul_eq_mul, weighted_count]
  rw [Finset.sum_comm]
  have hcard : (Fintype.card (E → Bool) : ℝ) ≠ 0 :=
    Nat.cast_ne_zero.mpr Fintype.card_ne_zero
  simp only [Finset.sum_sub_distrib, sum_character_mul, sum_character hne, sub_zero,
    Finset.sum_ite_eq, Finset.mem_filter, hC, true_and, hj, ← Subtype.ext_iff]
  split <;> simp [hcard]

/-- The linear span is the whole coordinate space, even if `F` is empty. -/
theorem span_negativeVector (F : Finset (Finset E)) (hne : ∀ C ∈ F, C.Nonempty) :
    Submodule.span ℝ (Set.range (negativeVector F)) = ⊤ := by
  let W := Submodule.span ℝ (Set.range (negativeVector F))
  have hb (j : ↥(lengths F)) : (fun k => if j = k then (1 : ℝ) else 0) ∈ W := by
    obtain ⟨C, hC, hj⟩ := Finset.mem_image.mp j.property
    rw [← extract_coordinate F j hC (hne C hC) hj]
    exact W.smul_mem _ (W.sum_mem fun σ _ =>
      W.smul_mem _ (Submodule.subset_span (Set.mem_range_self σ)))
  apply top_unique
  intro x _
  have hx : x = ∑ j : ↥(lengths F), x j • (fun k => if j = k then (1 : ℝ) else 0) := by
    funext k
    simp [Finset.sum_apply]
  rw [hx]
  exact W.sum_mem fun j _ => W.smul_mem _ (hb j)

/-- Theorem 16 for a finite family of distinct nonempty edge sets. -/
theorem finrank_negativeVector (F : Finset (Finset E)) (hne : ∀ C ∈ F, C.Nonempty) :
    Module.finrank ℝ (Submodule.span ℝ (Set.range (negativeVector F))) = (lengths F).card := by
  rw [span_negativeVector F hne, finrank_top, Module.finrank_pi, Fintype.card_coe]

/-- Affine dimension agrees, since an all-positive signing realizes the origin. -/
theorem affine_finrank_negativeVector (F : Finset (Finset E)) (hne : ∀ C ∈ F, C.Nonempty) :
    Module.finrank ℝ (vectorSpan ℝ (Set.range (negativeVector F))) = (lengths F).card := by
  rw [vectorSpan_range_eq_span_range_vsub_right ℝ (negativeVector F) (fun _ => false)]
  rw [negativeVector_all_positive F]
  rw [show (fun i => negativeVector F i -ᵥ 0) = negativeVector F from
    funext fun i => sub_zero (negativeVector F i)]
  exact finrank_negativeVector F hne

section Graph

variable {V : Type*} {G : SimpleGraph V} [DecidableEq V]

/-- Forget order, orientation and repetitions, keeping the proof that each edge
belongs to the graph. -/
def walkEdges {u v : V} (p : G.Walk u v) : Finset G.edgeSet :=
  p.edges.attach.toFinset.map
    ⟨fun e : { x // x ∈ p.edges } =>
      (⟨e.val, p.edges_subset_edgeSet e.property⟩ : G.edgeSet),
      fun _ _ h => Subtype.ext (congrArg (fun e : G.edgeSet => e.val) h)⟩

lemma mem_walkEdges {u v : V} (p : G.Walk u v) (e : G.edgeSet) :
    e ∈ walkEdges p ↔ e.val ∈ p.edges := by
  rw [walkEdges, Finset.mem_map]
  constructor
  · rintro ⟨e', _, rfl⟩
    exact e'.property
  · intro he
    exact ⟨⟨e.val, he⟩, List.mem_toFinset.mpr (List.mem_attach _ _), rfl⟩

lemma walkEdges_card {u : V} {p : G.Walk u u} (hp : p.IsCycle) :
    (walkEdges p).card = p.length := by
  rw [walkEdges, Finset.card_map, List.toFinset_card_of_nodup hp.edges_nodup.attach,
    List.length_attach, SimpleGraph.Walk.length_edges]

/-- On a cycle the edge-set character agrees with multiplying the signs in walk order. -/
lemma character_walkEdges {u : V} {p : G.Walk u u} (hp : p.IsCycle)
    (σ : G.edgeSet → Bool) :
    character (walkEdges p) σ = (p.edges.attach.map fun e =>
      if σ ⟨e.val, p.edges_subset_edgeSet e.property⟩ then (-1 : ℝ) else 1).prod := by
  rw [character, walkEdges, Finset.prod_map, List.prod_toFinset _ hp.edges_nodup.attach]
  rfl

variable (G) [Fintype G.edgeSet]

/-- The family of undirected simple cycles, identified by their edge sets. -/
def cycles : Finset (Finset G.edgeSet) := by
  classical
  exact Finset.univ.filter fun C => ∃ (v : V) (p : G.Walk v v), p.IsCycle ∧ walkEdges p = C

lemma mem_cycles {C : Finset G.edgeSet} :
    C ∈ cycles G ↔ ∃ (v : V) (p : G.Walk v v), p.IsCycle ∧ walkEdges p = C := by
  classical
  simp [cycles]

lemma cycles_nonempty : ∀ C ∈ cycles G, C.Nonempty := by
  intro C hC
  obtain ⟨v, p, hp, rfl⟩ := (mem_cycles G).mp hC
  rw [← Finset.card_pos, walkEdges_card hp]
  exact lt_of_lt_of_le (by decide : 0 < 3) hp.three_le_length

/-- The coordinate lengths are precisely the lengths of simple closed walks. -/
theorem mem_cycle_lengths {n : ℕ} :
    n ∈ lengths (cycles G) ↔ ∃ (v : V) (p : G.Walk v v), p.IsCycle ∧ p.length = n := by
  constructor
  · intro hn
    obtain ⟨C, hC, hcard⟩ := Finset.mem_image.mp hn
    obtain ⟨v, p, hp, rfl⟩ := (mem_cycles G).mp hC
    exact ⟨v, p, hp, (walkEdges_card hp).symm.trans hcard⟩
  · rintro ⟨v, p, hp, rfl⟩
    exact Finset.mem_image.mpr ⟨walkEdges p, (mem_cycles G).mpr ⟨v, p, hp, rfl⟩,
      walkEdges_card hp⟩

theorem graph_span :
    Submodule.span ℝ (Set.range (negativeVector (cycles G))) = ⊤ :=
  span_negativeVector _ (cycles_nonempty G)

/-- Schaefer–Zaslavsky Conjecture 1.1, for every simple graph with finitely
many edges; signings are precisely the functions `G.edgeSet → Bool`. -/
theorem graph_finrank :
    Module.finrank ℝ (Submodule.span ℝ (Set.range (negativeVector (cycles G)))) =
      (lengths (cycles G)).card :=
  finrank_negativeVector _ (cycles_nonempty G)

theorem graph_affine_finrank :
    Module.finrank ℝ (vectorSpan ℝ (Set.range (negativeVector (cycles G)))) =
      (lengths (cycles G)).card :=
  affine_finrank_negativeVector _ (cycles_nonempty G)

end Graph
end NCV.Dimension
