import NCV.Witnesses
import NCV.Transfer

/-!
The precise remaining obligation in the collision proof. `BlockCount` equates
an extension sum on graph cycles with the finite-list calculation. It is proved for all n ≥ 8 by
`NCV.Tour.blockCount` in NCV.Completion, via a separate, verified directed
recursion. This file preserves the original statement of the reduction.
-/
noncomputable section
namespace NCV.Reduction
open NCV.Dimension NCV.TreeSeparation

abbrev K (n : ℕ) := (⊤ : SimpleGraph (Fin n))
abbrev Index (n : ℕ) := ↥(lengths (cycles (K n)))

def negSet (n : ℕ) (g : Certificates.Graph) : Finset (K n).edgeSet :=
  Finset.univ.filter fun e => Sym2.lift ⟨edge (n := n) g, edge_symm g⟩ e.val = true

theorem on_edge {n : ℕ} (g : Certificates.Graph) (i j : Fin n) (h : s(i,j) ∈ (K n).edgeSet) :
    Transfer.signing (negSet n g) ⟨s(i,j), h⟩ = edge g i j := by
  simp [Transfer.signing, negSet, Sym2.lift_mk]

def graphVector (n : ℕ) (g : Certificates.Graph) : Index n → ℝ :=
  negativeVector (cycles (K n)) (Transfer.signing (negSet n g))

/-- No `Certificates.vector` in this statement: the counts refer to actual
cycle edge sets of the complete graph, and the obstruction quantifies over
permutations and all vertex switches. -/
def Collision (n : ℕ) : Prop :=
  ∃ g h : Certificates.Graph, Certificates.simple n g ∧ Certificates.simple n h ∧
    graphVector n g = graphVector n h ∧ Witnesses.Separate n g h

/-- The original path-contraction and enumerator correctness obligation.
It suffices to establish it for the ten specific lists (and padded trees). -/
def BlockCount (n : ℕ) : Prop :=
  ∀ g : Certificates.Graph, g = (Witnesses.pair n).1 ∨ g = (Witnesses.pair n).2 → ∀ j : Index n,
    (∑ F ∈ (negSet n g).powerset.erase ∅, Transfer.contribution (cycles (K n)) j.val F) =
    (((Certificates.vector n g)[j.val-3]?.getD 0 : ℤ) : ℝ)

/-- Conditional, not an unconditional proof of `Collision`. -/
theorem collision_of_blockCount (n : ℕ) (hn : 8 ≤ n) (bridge : BlockCount n) : Collision n := by
  obtain ⟨hg, hh, counts, sep⟩ := Witnesses.chosen n hn
  refine ⟨(Witnesses.pair n).1, (Witnesses.pair n).2, hg, hh, ?_, sep⟩
  funext j
  unfold graphVector
  rw [Transfer.subset_formula, Transfer.subset_formula, bridge _ (.inl rfl) j, bridge _ (.inr rfl) j, counts]
end NCV.Reduction
