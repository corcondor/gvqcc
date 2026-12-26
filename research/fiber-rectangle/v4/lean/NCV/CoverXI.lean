import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.Perm
import Mathlib.Data.Fintype.Pi
import Mathlib.Data.List.Chain
import Mathlib.SetTheory.Cardinal.Finite

/-!
# Arc contraction counts cubic covers

Each vertex has three numbered outgoing darts. Reversal pairs the two ends
of an edge. The tensor sum counts labeled covering maps, not isomorphism
classes. Its proof needs neither connectedness nor simplicity. We separately
show surjectivity for connected targets and preservation of reduced walks.
-/

noncomputable section
namespace NCV.CoverXI
open scoped Classical

abbrev Dart (V : Type*) := V × Fin 3

/-- We permit even fixed points of reversal; ordinary edges have two darts. -/
structure Cubic (V : Type*) where
  rev : Dart V → Dart V
  invol : Function.Involutive rev

variable {B H : Type*} (G : Cubic B) (T : Cubic H)

/-- A vertex map together with a bijection on each star. -/
abbrev Assignment (B H : Type*) := (B → H) × (B → Equiv.Perm (Fin 3))

def onDarts (a : Assignment B H) (d : Dart B) : Dart H :=
  (a.1 d.1, a.2 d.1 d.2)

def Commutes (x : Dart B → Dart H) : Prop :=
  ∀ d, x (G.rev d) = T.rev (x d)

abbrev Cover := {a : Assignment B H // Commutes G T (onDarts a)}

/-- The triple has constant origin and no repeated port number. -/
def Star (t : Fin 3 → Dart H) : Prop :=
  (∀ i, (t i).1 = (t 0).1) ∧ Function.Injective (fun i => (t i).2)

def Allowed (x : Dart B → Dart H) : Prop :=
  (∀ b, Star (fun i => x (b, i))) ∧ Commutes G T x

theorem onDarts_injective : Function.Injective (onDarts (B := B) (H := H)) := by
  intro a b h
  apply Prod.ext
  · exact funext fun v => congrArg (fun x => (x (v, 0)).1) h
  · exact funext fun v => Equiv.ext fun i => congrArg (fun x => (x (v, i)).2) h

/-- Each allowed labeling recovers a unique cover: read the common vertex
at port zero and the permutation from the three second coordinates. -/
def coverEquivAllowed : Cover G T ≃ {x // Allowed G T x} :=
  Equiv.ofBijective (fun a => ⟨onDarts a.val,
    (fun b => ⟨fun _ => rfl, (a.val.2 b).injective⟩), a.property⟩) (by
    constructor
    · intro a b h
      exact Subtype.ext (onDarts_injective (congrArg Subtype.val h))
    · rintro ⟨x, hx, hrev⟩
      let a : Assignment B H := (fun b => (x (b, 0)).1, fun b =>
        Equiv.ofBijective (fun i => (x (b, i)).2)
          (Finite.injective_iff_bijective.mp (hx b).2))
      have ha : onDarts a = x := by
        funext ⟨b, i⟩
        exact Prod.ext ((hx b).1 i).symm rfl
      exact ⟨⟨a, by rw [ha]; exact hrev⟩, Subtype.ext ha⟩)

/-! ## Vertex and reversal factors -/

def vertexTensor (t : Fin 3 → Dart H) : ℕ := if Star t then 1 else 0

def edgeTensor (d e : Dart H) : ℕ := if e = T.rev d then 1 else 0

/-- A set of test darts may contain one representative of each edge or both. -/
def MeetsEdges (s : Finset (Dart B)) : Prop := ∀ d, d ∈ s ∨ G.rev d ∈ s

theorem commutes_iff_on {s : Finset (Dart B)} (hs : MeetsEdges G s)
    (x : Dart B → Dart H) :
    Commutes G T x ↔ ∀ d ∈ s, x (G.rev d) = T.rev (x d) := by
  refine ⟨fun h d _ => h d, fun h d => ?_⟩
  rcases hs d with hd | hd
  · exact h d hd
  · have he := h _ hd
    rw [G.invol d] at he
    rw [he, T.invol]

section Finite
variable [Fintype B]

def weight (s : Finset (Dart B)) (x : Dart B → Dart H) : ℕ :=
  (∏ b, vertexTensor (fun i => x (b, i))) *
  (∏ d ∈ s, edgeTensor T (x d) (x (G.rev d)))

theorem weight_eq_indicator {s : Finset (Dart B)} (hs : MeetsEdges G s)
    (x : Dart B → Dart H) :
    weight G T s x = if Allowed G T x then 1 else 0 := by
  unfold weight vertexTensor edgeTensor Allowed
  rw [Fintype.prod_boole, Finset.prod_boole]
  simp only [← commutes_iff_on G T hs x]
  by_cases h : Commutes G T x <;> simp [h]

variable [Fintype H]

def contraction (s : Finset (Dart B)) : ℕ := ∑ x, weight G T s x

/-- The contraction is exactly the number of pairs (vertex map, local
permutations) commuting with reversal. No factor for port order remains. -/
theorem contraction_eq_card_cover {s : Finset (Dart B)} (hs : MeetsEdges G s) :
    contraction G T s = Nat.card (Cover G T) := by
  unfold contraction
  simp_rw [weight_eq_indicator G T hs]
  rw [Finset.sum_boole, Nat.card_congr (coverEquivAllowed G T),
    Nat.card_eq_fintype_card, Fintype.card_subtype, Nat.cast_id]

theorem all_darts_eq_card_cover :
    contraction G T Finset.univ = Nat.card (Cover G T) :=
  contraction_eq_card_cover G T fun d => Or.inl (Finset.mem_univ d)

end Finite

/-! ## Connectivity and walks -/

/-- A nonempty vertex set closed under traversing edges is the whole graph. -/
def Connected : Prop := ∀ P : H → Prop, (∃ v, P v) →
  (∀ d : Dart H, P d.1 → P (T.rev d).1) → ∀ v, P v

variable {G T}

theorem cover_surjective [Nonempty B] (c : Cover G T) (ht : Connected T) :
    Function.Surjective c.val.1 := by
  obtain ⟨b⟩ := ‹Nonempty B›
  apply ht (fun h => ∃ v, c.val.1 v = h) ⟨_, b, rfl⟩
  rintro ⟨h, j⟩ ⟨v, hv⟩
  change c.val.1 v = h at hv
  subst h
  obtain ⟨i, hi⟩ := (c.val.2 v).surjective j
  subst j
  exact ⟨(G.rev (v, i)).1, congrArg Prod.fst (c.property (v, i))⟩

/-- Consecutive darts are incident and the second does not reverse the first. -/
def ReducedStep (G : Cubic B) (d e : Dart B) : Prop :=
  (G.rev d).1 = e.1 ∧ G.rev d ≠ e

theorem map_reducedStep (c : Cover G T) (d e : Dart B) (h : ReducedStep G d e) :
    ReducedStep T (onDarts c.val d) (onDarts c.val e) := by
  unfold ReducedStep
  rw [← c.property d]
  refine ⟨congrArg c.val.1 h.1, fun he => h.2 (Prod.ext h.1 ?_)⟩
  have hi : c.val.2 (G.rev d).1 (G.rev d).2 = c.val.2 e.1 e.2 := congrArg Prod.snd he
  rw [h.1] at hi
  exact (c.val.2 e.1).injective hi

theorem map_reduced_walk (c : Cover G T) {w : List (Dart B)}
    (hw : List.Chain' (ReducedStep G) w) :
    List.Chain' (ReducedStep T) (w.map (onDarts c.val)) ∧
      (w.map (onDarts c.val)).length = w.length :=
  ⟨List.chain'_map_of_chain' _ (map_reducedStep c) hw, List.length_map _⟩

/-- A nonempty cyclically reduced walk includes the last-to-first test.
Its image need not be a simple cycle. -/
theorem map_cyclically_reduced (c : Cover G T) {d : Dart B} {w : List (Dart B)}
    (hw : List.Chain (ReducedStep G) d (w ++ [d])) :
    List.Chain (ReducedStep T) (onDarts c.val d)
      (w.map (onDarts c.val) ++ [onDarts c.val d]) ∧
    ((d :: w).map (onDarts c.val)).length = (d :: w).length := by
  refine ⟨?_, List.length_map _⟩
  simpa only [List.map_append, List.map_cons, List.map_nil] using
    List.chain_map_of_chain _ (map_reducedStep c) hw

end NCV.CoverXI
