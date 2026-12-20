import NCV.SignLink
import NCV.Evaluate

/-! The signed directed computation yields the actual undirected negative counts.
The factor four is two orientations times the sign change of two. -/
namespace NCV.Tour
open NCV.Dimension NCV.Reduction

lemma within_simple {n : ℕ} {g : Certificates.Graph} (hg : Certificates.simple n g) :
    Within (Finset.range n) (arcs g) := by
  intro e he
  obtain ⟨⟨a,b⟩, he, h⟩ := List.mem_flatMap.mp he
  have hab := List.all_eq_true.mp hg.2 _ he
  simp only [Bool.and_eq_true, decide_eq_true_eq] at hab
  simp only [List.mem_cons, List.not_mem_nil, or_false] at h
  rcases h with rfl | rfl <;> simp [hab.2, lt_trans hab.1 hab.2]

theorem graph_value {n : ℕ} (g : Certificates.Graph) (hg : Certificates.simple n g) (j : Index n) :
    4 * graphVector n g j = ((base n j.val 0 - eval (expansion g) n j.val : ℤ) : ℝ) := by
  have hj := (index_bounds j).1
  have h0 : Certificates.simple n [] := by simp [Certificates.simple]
  have hb := total_character [] h0 hj
  rw [show arcs [] = [] from rfl, empty_total _ _ (Finset.empty_subset _) (by omega),
    Finset.card_range, Finset.card_empty] at hb
  have hz (C : Finset (K n).edgeSet) : character C (Transfer.signing (negSet n [])) = 1 := by
    have he : negSet n [] = ∅ := by
      ext ⟨e,hm⟩
      induction e using Sym2.inductionOn with
      | _ u v => simp [negSet, Sym2.lift_mk, TreeSeparation.edge]
    simp [character, Transfer.signing, he]
  simp_rw [hz] at hb
  rw [Int.cast_sub, ← eval_expansion (within_simple hg) (by omega), total_character g hg hj,
      hb, ← mul_sub, ← Finset.sum_sub_distrib, ← negative_formula]
  ring

/-- Direct graph collision from the directed coefficient identity. -/
theorem of_pair_eval (n : ℕ) (hn : 8 ≤ n)
    (h : ∀ j : ℕ, 3 ≤ j → j ≤ n → eval (expansion (Witnesses.pair n).1) n j =
      eval (expansion (Witnesses.pair n).2) n j) : Collision n := by
  obtain ⟨hg, hh, _, sep⟩ := Witnesses.chosen n hn
  refine ⟨(Witnesses.pair n).1, (Witnesses.pair n).2, hg, hh, ?_, sep⟩
  funext j
  apply mul_left_cancel₀ (show (4 : ℝ) ≠ 0 by norm_num)
  rw [graph_value _ hg, graph_value _ hh, h j.val (index_bounds j).1 (index_bounds j).2]
end NCV.Tour
