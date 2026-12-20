import NCV.Exact
import NCV.TableMatch
import NCV.Coefficients

/-!
# Closing the negative-cycle collision theorem

There are two final routes. `collision` bypasses the old list-profile algorithm
entirely. `blockCount` checks that algorithm for exactly the witness lists
specified in `Reduction.BlockCount`. Thus `collisionViaBlocks` also discharges
the formerly conditional reduction, without assuming the graph interpretation
of any executable formula.
-/
namespace NCV.Tour
open NCV.Reduction NCV.Witnesses

/-- The graph statement for every order ≥ 8, via directed deletion–contraction. -/
theorem collision (n : ℕ) (hn : 8 ≤ n) : Collision n :=
  of_pair_eval n hn (fun j => pair_eval n j hn)

private lemma finite_check {n j : ℕ} {g : Certificates.Graph} {ls vs : List ℤ}
    (hk : (List.range (n+1)).map (eval (expansion g) n) = ls)
    (hv : Certificates.vector n g = vs)
    (exact_entries : ∀ i : Fin (n+1), 3 ≤ i.val →
      ls[i.val]?.getD 0 = base n i.val 0 - 4 * (vs[i.val-3]?.getD 0))
    (hj : 3 ≤ j) (hjn : j ≤ n) :
    eval (expansion g) n j = base n j 0 - 4 * ((Certificates.vector n g)[j-3]?.getD 0) := by
  have he := exact_entries ⟨j, Nat.lt_succ_of_le hjn⟩ hj
  simp only [← hk, List.getElem?_map, List.getElem?_range (Nat.lt_succ_of_le hjn),
    Option.map_some, Option.getD_some] at he
  rw [hv]
  exact he

private lemma chosen_left (n j : ℕ) (hn : 8 ≤ n) (hj : 3 ≤ j) (hjn : j ≤ n) :
    eval (expansion (pair n).1) n j = base n j 0 - 4 * ((Certificates.vector n (pair n).1)[j-3]?.getD 0) := by
  by_cases h8 : n = 8
  · subst n; exact finite_check coefficients8A Certificates.vector8.1 (by decide +kernel) hj hjn
  by_cases h9 : n = 9
  · subst n; exact finite_check coefficients9A Certificates.vector9.1 (by decide +kernel) hj hjn
  by_cases h10 : n = 10
  · subst n; exact finite_check coefficients10A Certificates.vector10.1 (by decide +kernel) hj hjn
  by_cases h11 : n = 11
  · subst n; exact finite_check coefficients11A Certificates.vector11.1 (by decide +kernel) hj hjn
  have h12 : 12 ≤ n := by omega
  have hpair : (pair n).1 = Certificates.treeA := by simp [pair,h8,h9,h10,h11]
  have ht : expansion Certificates.treeA = reference := treeA_coeff
  rw [hpair, ht, reference_eval n j h12 hj hjn, Certificates.vector, List.getElem?_map,
    List.getElem?_range (show j-3 < n-2 by omega)]
  change _ = base n j 0 - 4 * Certificates.expansion Certificates.treeA n (j-3+3)
  rw [Nat.sub_add_cancel hj]

/-- This is the old obligation as stated in the original `Reduction.lean`. -/
theorem blockCount (n : ℕ) (hn : 8 ≤ n) : BlockCount n := by
  intro g hg j
  obtain ⟨hj,hjn⟩ := index_bounds j
  obtain ⟨ha,hb,eqc,_⟩ := chosen n hn
  have simple : Certificates.simple n g := by rcases hg with rfl|rfl <;> assumption
  have he : eval (expansion g) n j.val =
      base n j.val 0 - 4 * ((Certificates.vector n g)[j.val-3]?.getD 0) := by
    rcases hg with rfl|rfl
    · exact chosen_left n j.val hn hj hjn
    · rw [← pair_eval n j.val hn hj hjn, ← eqc]
      exact chosen_left n j.val hn hj hjn
  rw [← Transfer.subset_formula]
  change graphVector n g j = _
  apply mul_left_cancel₀ (show (4:ℝ) ≠ 0 by norm_num)
  rw [graph_value _ simple, he, sub_sub_cancel]
  push_cast
  rfl

theorem collisionViaBlocks (n : ℕ) (hn : 8 ≤ n) : Collision n :=
  collision_of_blockCount n hn (blockCount n hn)
end NCV.Tour
