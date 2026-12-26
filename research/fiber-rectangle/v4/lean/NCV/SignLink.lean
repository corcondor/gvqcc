import NCV.Weights
import NCV.Reduction
import NCV.Orientation

/-! Relate the signed sum over directed tours to counts of negative undirected cycles. -/
noncomputable section
namespace NCV.Tour
open NCV.Dimension NCV.Reduction NCV.Certificates
open NCV.TreeSeparation (edge)

variable {n j : ℕ} {x : State}

private lemma mem_negSet (g : Graph) (u v : Fin n) (h : s(u,v) ∈ (K n).edgeSet) :
    (⟨s(u,v),h⟩ : (K n).edgeSet) ∈ negSet n g ↔
      (u.val,v.val) ∈ g ∨ (v.val,u.val) ∈ g := by
  simp [negSet, Sym2.lift_mk, edge, List.contains_iff_mem]

private lemma negSet_nil (n : ℕ) : negSet n [] = ∅ := by
  ext ⟨e,he⟩
  induction e using Sym2.inductionOn with
  | _ u v => simp [mem_negSet]

private lemma negSet_cons (g : Graph) (a b : Fin n) (h : s(a,b) ∈ (K n).edgeSet) :
    negSet n ((a.val,b.val)::g) = insert ⟨s(a,b),h⟩ (negSet n g) := by
  ext ⟨e,he⟩
  induction e using Sym2.inductionOn with
  | _ u v =>
    simp only [Finset.mem_insert, mem_negSet, List.mem_cons, Prod.mk.injEq,
      Subtype.mk.injEq, Sym2.eq_iff, Fin.ext_iff]
    tauto

private lemma character_prod (g : Graph) (C : Finset (K n).edgeSet) :
    character C (Transfer.signing (negSet n g)) =
      ∏ e ∈ negSet n g, if e ∈ C then (-1 : ℝ) else 1 := by
  have step (e : (K n).edgeSet) : (1 + if e ∈ C then (-2 : ℝ) else 0) =
      (if e ∈ C then -1 else 1) := by split <;> norm_num
  simpa only [Expansion.sign, character, Transfer.signing, decide_eq_true_eq, step]
    using Expansion.sign_flip_product (negSet n g) C

private lemma wt_cons (hj : 3 ≤ j) (hx : x ∈ tours (Finset.range n) ∅ j)
    (a b : Fin n) (h : s(a,b) ∈ (K n).edgeSet) (g : Graph) :
    (wt x (arcs ((a.val,b.val)::g)) : ℝ) =
      (if (⟨s(a,b),h⟩ : (K n).edgeSet) ∈ forget n x then (-1 : ℝ) else 1) * wt x (arcs g) := by
  simp only [mem_forget]
  have hn : Hit x (a.val,b.val) → ¬Hit x (b.val,a.val) := by
    rintro ⟨ha, hab⟩ ⟨_, hba⟩
    exact tour_step2_ne hj hx ha ((congrArg x.2 hab).trans hba)
  by_cases ha : Hit x (a.val,b.val)
  · simp [arcs, wt, ha, hn ha]
  · by_cases hb : Hit x (b.val,a.val) <;> simp [arcs, wt, ha, hb]

/-- Each listed edge contributes once exactly when the tour traverses it in one direction. -/
lemma wt_forget (hj : 3 ≤ j) (hx : x ∈ tours (Finset.range n) ∅ j)
    (g : Graph) (hg : simple n g) :
    (wt x (arcs g) : ℝ) = character (forget n x) (Transfer.signing (negSet n g)) := by
  rw [character_prod]
  induction g with
  | nil => simp [arcs, wt, negSet_nil]
  | cons e g ih =>
    obtain ⟨a,b⟩ := e
    simp only [simple, List.nodup_cons, List.all_cons, Bool.and_eq_true, decide_eq_true_eq] at hg
    obtain ⟨⟨habs, hd⟩, ⟨hab,hb⟩, ht⟩ := hg
    let u : Fin n := ⟨a, lt_trans hab hb⟩
    let v : Fin n := ⟨b, hb⟩
    have he : s(u,v) ∈ (K n).edgeSet := ((K n).mem_edgeSet).mpr
      ((SimpleGraph.top_adj u v).mpr (fun h => hab.ne (congrArg Fin.val h)))
    have hfresh : (⟨s(u,v),he⟩ : (K n).edgeSet) ∉ negSet n g := by
      rw [mem_negSet]
      rintro (hm | hm)
      · exact habs hm
      · have hba := List.all_eq_true.mp ht (b,a) hm
        simp only [Bool.and_eq_true, decide_eq_true_eq] at hba
        exact (not_lt_of_ge hab.le) hba.1
    rw [wt_cons hj hx u v he g, negSet_cons g u v he, Finset.prod_insert hfresh, ih ⟨hd, ht⟩]

lemma negative_formula (g : Graph) (j : Index n) :
    (2 : ℝ) * graphVector n g j = ∑ C ∈ (cycles (K n)).filter (fun C => C.card = j.val),
      (1 - character C (Transfer.signing (negSet n g))) := by
  rw [graphVector, negativeVector, Finset.natCast_card_filter, Finset.mul_sum]
  refine Finset.sum_congr rfl (fun C _ => ?_)
  rcases mul_self_eq_one_iff.mp (character_mul_self C (Transfer.signing (negSet n g))) with h | h <;>
    norm_num [h]

lemma index_bounds (j : Index n) : 3 ≤ j.val ∧ j.val ≤ n := by
  obtain ⟨v,p,hp,he⟩ := (mem_cycle_lengths (K n)).mp j.property
  rw [← he]
  exact ⟨hp.three_le_length, by simpa using hp.support_nodup.length_le_card⟩

lemma total_character (g : Graph) (hg : simple n g) (hj : 3 ≤ j) :
    (total (Finset.range n) ∅ j (arcs g) : ℝ) =
      2 * ∑ C ∈ (cycles (K n)).filter (fun C => C.card = j),
        character C (Transfer.signing (negSet n g)) := by
  rw [total, Int.cast_sum, ← sum_forget hj (space (Finset.range n) ∅ j)
    (fun _ => mem_space) (fun C => character C (Transfer.signing (negSet n g)))]
  exact Finset.sum_congr rfl (fun _ hx => wt_forget hj (mem_space.mp hx) g hg)

/-- Equal signed tour totals determine equal negative cycle vectors. -/
theorem same_graphVector (g h : Graph) (hg : simple n g) (hh : simple n h)
    (same : ∀ j : ℕ, 3 ≤ j → j ≤ n → total (Finset.range n) ∅ j (arcs g) =
      total (Finset.range n) ∅ j (arcs h)) : graphVector n g = graphVector n h := by
  funext j
  obtain ⟨hj, hjn⟩ := index_bounds j
  have hs := congrArg (Int.cast : ℤ → ℝ) (same j.val hj hjn)
  rw [total_character g hg hj, total_character h hh hj] at hs
  apply mul_left_cancel₀ (show (2 : ℝ) ≠ 0 by norm_num)
  rw [negative_formula, negative_formula, Finset.sum_sub_distrib, Finset.sum_sub_distrib,
    mul_left_cancel₀ (show (2 : ℝ) ≠ 0 by norm_num) hs]

end NCV.Tour
