import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Fintype.Fin
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Finset.Card

/-!
# Switching separation of the two trees, uniformly for n ≥ 12

A signing of the complete graph is read on distinct vertices, with `true`
meaning negative. For a nonconstant switch, take a leaf `x` of the first tree
and any `y` of opposite switching sign. Every vertex must be in a negative
neighborhood of `x` or `y`, before or after switching. The four neighborhoods
have total size at most `1 + 3 + 3 + 3`, too small to cover the graph.

Ordinary isomorphism is ruled out by the number of two-step walks starting
at a vertex. Only the fixed 12-vertex cores require finite computation.
-/

namespace NCV.TreeSeparation

abbrev Graph := List (ℕ × ℕ)
abbrev Signing (n : ℕ) := Fin n → Fin n → Bool

variable {n : ℕ}

/-- Undirected negative-edge list. Vertices not mentioned have no negative edges. -/
def edge (g : Graph) (x y : Fin n) : Bool :=
  g.contains (x.val, y.val) || g.contains (y.val, x.val)

theorem edge_symm (g : Graph) (x y : Fin n) : edge g x y = edge g y x :=
  Bool.or_comm _ _

/-- Switching by vertex signs `d`, together with the relabeling `π`.
XOR represents multiplication of signs under the negative-bit convention. -/
def Switches (S T : Signing n) (π : Equiv.Perm (Fin n)) (d : Fin n → Bool) : Prop :=
  ∀ x y, x ≠ y → T (π x) (π y) = (S x y ^^ (d x ^^ d y))

def neighbors (S : Signing n) (x : Fin n) : Finset (Fin n) :=
  Finset.univ.filter fun y => x ≠ y ∧ S x y = true

def degree (S : Signing n) (x : Fin n) : ℕ := (neighbors S x).card

/-- Number of negative-graph walks of length two from `x`, allowing backtracking. -/
def score (S : Signing n) (x : Fin n) : ℕ := ∑ y ∈ neighbors S x, degree S y

lemma mem_neighbors {S : Signing n} {x y : Fin n} :
    y ∈ neighbors S x ↔ x ≠ y ∧ S x y = true := by
  simp [neighbors]

section Rigidity

variable {S T : Signing n} {π : Equiv.Perm (Fin n)} {d : Fin n → Bool}

/-- Union of the before and after neighborhoods, both in the original labels. -/
private def cover (S T : Signing n) (π : Equiv.Perm (Fin n)) (x : Fin n) :=
  neighbors S x ∪ (neighbors T (π x)).map π.symm.toEmbedding

private lemma cover_card (x : Fin n) :
    (cover S T π x).card ≤ degree S x + degree T (π x) := by
  unfold cover degree
  exact (Finset.card_union_le _ _).trans (by rw [Finset.card_map])

private lemma mem_cover (h : Switches S T π d) {x z : Fin n} (hd : d x ≠ d z) :
    z ∈ cover S T π x := by
  have hxz : x ≠ z := fun he => hd (congrArg d he)
  apply Finset.mem_union.mpr
  by_cases hs : S x z = true
  · exact .inl (mem_neighbors.mpr ⟨hxz, hs⟩)
  · right
    refine Finset.mem_map.mpr ⟨π z, mem_neighbors.mpr ⟨π.injective.ne hxz, ?_⟩,
      π.symm_apply_apply z⟩
    rw [h x z hxz]
    have flip : ∀ a b c : Bool, a ≠ true → b ≠ c → (a ^^ (b ^^ c)) = true := by decide
    exact flip _ _ _ hs hd

/-- An opposite-sign pair forces a four-degree bound on the order. -/
theorem order_le_four_degrees (h : Switches S T π d) {x y : Fin n} (hd : d x ≠ d y) :
    n ≤ (degree S x + degree T (π x)) + (degree S y + degree T (π y)) := by
  have hsub : Finset.univ ⊆ cover S T π x ∪ cover S T π y := by
    intro z _
    apply Finset.mem_union.mpr
    by_cases hx : d x = d z
    · exact .inr (mem_cover h (fun hy => hd (hx.trans hy.symm)))
    · exact .inl (mem_cover h hx)
  calc
    n = (Finset.univ : Finset (Fin n)).card := (Finset.card_fin n).symm
    _ ≤ (cover S T π x ∪ cover S T π y).card := Finset.card_le_card hsub
    _ ≤ _ := (Finset.card_union_le _ _).trans (Nat.add_le_add (cover_card x) (cover_card y))

/-- In particular a switch between subcubic negative graphs must be constant
if the order is at least twelve and one source vertex has degree below three. -/
theorem switching_rigid (hn : 12 ≤ n) (hS : ∀ x, degree S x ≤ 3)
    (hT : ∀ x, degree T x ≤ 3) (hs : ∃ x, degree S x < 3) (h : Switches S T π d) :
    ∀ x y, x ≠ y → T (π x) (π y) = S x y := by
  obtain ⟨a, ha⟩ := hs
  have hc (z : Fin n) : d a = d z := by
    by_contra hd
    have := order_le_four_degrees h hd
    have ht := hT (π a)
    have hu := hT (π z)
    have hv := hS z
    omega
  intro x y hxy
  rw [h x y hxy, ← hc x, ← hc y]
  simp

private lemma neighbors_map (h : ∀ x y, x ≠ y → T (π x) (π y) = S x y) (x : Fin n) :
    neighbors T (π x) = (neighbors S x).map π.toEmbedding := by
  ext z
  obtain ⟨y, rfl⟩ := π.surjective z
  rw [mem_neighbors, Finset.mem_map]
  constructor
  · rintro ⟨hne, ht⟩
    have hxy := fun hxy : x = y => hne (congrArg π hxy)
    exact ⟨y, mem_neighbors.mpr ⟨hxy, (h x y hxy).symm.trans ht⟩, rfl⟩
  · rintro ⟨w, hw, he⟩
    have hwy : w = y := π.injective he
    subst w
    obtain ⟨hxy, hy⟩ := mem_neighbors.mp hw
    exact ⟨π.injective.ne hxy, (h x y hxy).trans hy⟩

/-- Ordinary relabeling preserves the two-step walk count at each vertex. -/
theorem score_relabel (h : ∀ x y, x ≠ y → T (π x) (π y) = S x y) (x : Fin n) :
    score T (π x) = score S x := by
  rw [score, score, neighbors_map h, Finset.sum_map]
  apply Finset.sum_congr rfl
  intro y _
  change degree T (π y) = degree S y
  rw [degree, degree, neighbors_map h, Finset.card_map]

end Rigidity

section Padding

/-- Both endpoints of each listed negative edge lie in the twelve-vertex core. -/
def Supported (g : Graph) : Prop := ∀ p ∈ g, p.1 < 12 ∧ p.2 < 12

variable {g : Graph}

lemma endpoints (hg : Supported g) {x y : Fin n} (he : edge g x y = true) :
    x.val < 12 ∧ y.val < 12 := by
  simp only [edge, Bool.or_eq_true, List.contains_iff_mem] at he
  rcases he with h | h
  · exact hg _ h
  · exact (hg _ h).symm

lemma neighbors_outside (hg : Supported g) {x : Fin n} (hx : ¬ x.val < 12) :
    neighbors (edge g) x = ∅ := by
  apply Finset.eq_empty_of_forall_not_mem
  intro y hy
  exact hx (endpoints hg (mem_neighbors.mp hy).2).1

lemma neighbors_pad (hn : 12 ≤ n) (hg : Supported g) (x : Fin 12) :
    neighbors (edge g) (Fin.castLEEmb hn x) =
      (neighbors (edge g) x).map (Fin.castLEEmb hn) := by
  ext z
  rw [mem_neighbors, Finset.mem_map]
  constructor
  · rintro ⟨hne, hz⟩
    let y : Fin 12 := ⟨z.val, (endpoints hg hz).2⟩
    exact ⟨y, mem_neighbors.mpr ⟨fun h => hne (congrArg (Fin.castLEEmb hn) h), hz⟩, rfl⟩
  · rintro ⟨y, hy, rfl⟩
    obtain ⟨hne, he⟩ := mem_neighbors.mp hy
    exact ⟨(Fin.castLEEmb hn).injective.ne hne, he⟩

lemma degree_pad (hn : 12 ≤ n) (hg : Supported g) (x : Fin 12) :
    degree (edge g) (Fin.castLEEmb hn x) = degree (edge g) x := by
  rw [degree, degree, neighbors_pad hn hg, Finset.card_map]

lemma score_pad (hn : 12 ≤ n) (hg : Supported g) (x : Fin 12) :
    score (edge g) (Fin.castLEEmb hn x) = score (edge g) x := by
  rw [score, score, neighbors_pad hn hg, Finset.sum_map]
  exact Finset.sum_congr rfl fun y _ => degree_pad hn hg y

lemma degree_bound (hn : 12 ≤ n) (hg : Supported g)
    (h : ∀ x : Fin 12, degree (edge g) x ≤ 3) (x : Fin n) : degree (edge g) x ≤ 3 := by
  by_cases hx : x.val < 12
  · exact (degree_pad hn hg ⟨x.val, hx⟩).le.trans (h _)
  · simp [degree, neighbors_outside hg hx]

lemma score_bound (hn : 12 ≤ n) (hg : Supported g)
    (h : ∀ x : Fin 12, score (edge g) x ≤ 7) (x : Fin n) : score (edge g) x ≤ 7 := by
  by_cases hx : x.val < 12
  · exact (score_pad hn hg ⟨x.val, hx⟩).le.trans (h _)
  · simp [score, neighbors_outside hg hx]

end Padding

/-- The fixed trees in §3.3, listed independently of the subset enumerator. -/
def treeA : Graph := [(0,8),(0,1),(1,2),(1,5),(2,3),(2,4),(5,6),(5,7),(8,9),(8,11),(9,10)]
def treeB : Graph := [(0,6),(0,10),(0,1),(1,2),(1,5),(2,3),(2,4),(6,7),(7,8),(7,9),(10,11)]

private theorem supportedA : Supported treeA := by unfold Supported; decide +kernel
private theorem supportedB : Supported treeB := by unfold Supported; decide +kernel

set_option maxHeartbeats 4000000 in
set_option maxRecDepth 4096 in
theorem core_facts : (∀ x : Fin 12, degree (edge treeA) x ≤ 3) ∧
    (∀ x : Fin 12, degree (edge treeB) x ≤ 3) ∧
    degree (edge treeA) (3 : Fin 12) = 1 ∧
    score (edge treeA) (1 : Fin 12) = 8 ∧
    (∀ x : Fin 12, score (edge treeB) x ≤ 7) := by decide +kernel

/-- These signings of the complete graph cannot be related by switching and
vertex relabeling, at any order from twelve onward. -/
theorem not_switching_equivalent (hn : 12 ≤ n) :
    ¬ ∃ (π : Equiv.Perm (Fin n)) (d : Fin n → Bool), Switches (edge treeA) (edge treeB) π d := by
  rintro ⟨π, d, h⟩
  obtain ⟨ha, hb, hleaf, hscore, hmax⟩ := core_facts
  have hs : ∃ x : Fin n, degree (edge treeA) x < 3 := by
    refine ⟨Fin.castLEEmb hn 3, ?_⟩
    rw [degree_pad hn supportedA, hleaf]
    decide
  have hi := switching_rigid hn (degree_bound hn supportedA ha) (degree_bound hn supportedB hb) hs h
  have he := score_relabel hi (Fin.castLEEmb hn 1)
  rw [score_pad hn supportedA, hscore] at he
  have hm := score_bound hn supportedB hmax (π (Fin.castLEEmb hn 1))
  omega

end NCV.TreeSeparation
