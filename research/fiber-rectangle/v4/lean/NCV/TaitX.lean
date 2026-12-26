import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Fintype.Perm
import Mathlib.Data.Fintype.Pi
import Mathlib.SetTheory.Cardinal.Finite

/-!
# Tait's local rule and the fourfold translation factor

`t i` lists the three edges at a cubic vertex, or around a dual triangle.
The local rule needs no embedding or incidence assumptions. Differences of
proper vertex colors always give flows on triangles. The reverse passage
requires integrability; we do not assume it follows from the local rule on
an arbitrary complex, or assert a four-color existence theorem.
-/

noncomputable section
namespace NCV.TaitX

abbrev K := ZMod 2 × ZMod 2
abbrev NZ := {x : K // x ≠ 0}

theorem card_K : Nat.card K = 4 := by
  simp [Nat.card_eq_fintype_card, K, ZMod.card]

theorem card_NZ : Fintype.card NZ = 3 := by decide

def palette : NZ ≃ Fin 3 := Fintype.equivFinOfCardEq card_NZ

/-- The entire local table consists of 27 triples of nonzero elements. -/
theorem sum_zero_iff_distinct : ∀ x y z : NZ,
    x.val + y.val + z.val = 0 ↔ x ≠ y ∧ x ≠ z ∧ y ≠ z := by decide

theorem sum_zero_iff_injective (f : Fin 3 → NZ) :
    (f 0).val + (f 1).val + (f 2).val = 0 ↔ Function.Injective f := by
  rw [sum_zero_iff_distinct]
  refine ⟨?_, fun h => ⟨h.ne (by decide), h.ne (by decide), h.ne (by decide)⟩⟩
  rintro ⟨h01, h02, h12⟩
  simp [Function.Injective, Fin.forall_fin_succ, h01, h01.symm, h02, h02.symm, h12, h12.symm]

variable {E I V : Type*} (t : I → Fin 3 → E)

/-- Nowhere-zero assignments satisfying conservation at every triple. -/
abbrev Flow := {f : E → NZ // ∀ i,
  (f (t i 0)).val + (f (t i 1)).val + (f (t i 2)).val = 0}

/-- Labeled proper three-edge-colorings, not modulo color permutations. -/
abbrev Tait := {c : E → Fin 3 // ∀ i, Function.Injective (c ∘ t i)}

/-- Relabeling the three nonzero values is a bijection, even for repeated
edges, isolated edges, or an empty family of constraints. -/
def flowEquivTait : Flow t ≃ Tait t :=
  Equiv.subtypeEquiv ((Equiv.refl E).arrowCongr palette) fun f => by
    apply forall_congr'
    intro i
    refine (sum_zero_iff_injective (f ∘ t i)).trans ?_
    exact ⟨fun h => palette.injective.comp h, fun h _ _ he => h (congrArg palette he)⟩

theorem card_flow_eq_card_tait [Finite E] : Nat.card (Flow t) = Nat.card (Tait t) :=
  Nat.card_congr (flowEquivTait t)

/-! ## Removing global color symmetry at a distinguished triple -/

abbrev Pinned (i : I) := {c : Tait t // ∀ j, c.val (t i j) = j}

def recolor (p : Equiv.Perm (Fin 3)) (c : Tait t) : Tait t :=
  ⟨p ∘ c.val, fun i => p.injective.comp (c.property i)⟩

/-- The colors on one triple uniquely determine the global relabeling. -/
def permPinnedEquiv (i : I) : Equiv.Perm (Fin 3) × Pinned t i ≃ Tait t :=
  Equiv.ofBijective (fun a => recolor t a.1 a.2.val) (by
    constructor
    · rintro ⟨p, c⟩ ⟨q, d⟩ h
      have he (e : E) : p (c.val.val e) = q (d.val.val e) :=
        congrArg (fun a : Tait t => a.val e) h
      have hp : p = q := by
        apply Equiv.ext
        intro j
        simpa only [c.property j, d.property j] using he (t i j)
      subst q
      exact Prod.ext rfl (Subtype.ext (Subtype.ext (funext fun e => p.injective (he e))))
    · intro c
      let p := Equiv.ofBijective (c.val ∘ t i)
        (Finite.injective_iff_bijective.mp (c.property i))
      have pinned (j : Fin 3) : (recolor t p.symm c).val (t i j) = j :=
        p.symm_apply_apply j
      exact ⟨⟨p, recolor t p.symm c, pinned⟩,
        Subtype.ext (funext fun e => p.apply_symm_apply (c.val e))⟩)

theorem card_tait_eq_six_mul [Finite E] (i : I) :
    Nat.card (Tait t) = 6 * Nat.card (Pinned t i) := by
  have h : Nat.card (Equiv.Perm (Fin 3)) = 6 := by
    rw [Nat.card_eq_fintype_card, Fintype.card_perm, Fintype.card_fin]
    rfl
  rw [← Nat.card_congr (permPinnedEquiv t i), Nat.card_prod, h]

theorem six_le_card_tait [Finite E] (i : I) (h : Nonempty (Tait t)) :
    6 ≤ Nat.card (Tait t) := by
  obtain ⟨c⟩ := h
  have : Nonempty (Pinned t i) := ⟨((permPinnedEquiv t i).symm c).2⟩
  rw [card_tait_eq_six_mul t i]
  exact Nat.le_mul_of_pos_right _ Nat.card_pos

theorem six_le_card_flow [Finite E] (i : I) (h : Nonempty (Flow t)) :
    6 ≤ Nat.card (Flow t) := by
  rw [card_flow_eq_card_tait]
  exact six_le_card_tait t i (h.map (flowEquivTait t))

/-! ## Proper vertex colors and their exact edge differences -/

variable (s d : E → V)

/-- Connectivity in induction form: no nontrivial cut has empty boundary. -/
def Connected (r : V) : Prop :=
  ∀ P : V → Prop, P r → (∀ e, P (s e) ↔ P (d e)) → ∀ v, P v

abbrev Proper := {c : V → K // ∀ e, c (s e) ≠ c (d e)}

/-- An edge assignment is exact if it admits a vertex potential. -/
def IsExact (f : E → NZ) : Prop :=
  ∃ c : V → K, ∀ e, (f e).val = c (s e) - c (d e)

abbrev Exact := {f : E → NZ // IsExact s d f}

def gradient (c : Proper s d) : Exact s d :=
  ⟨fun e => ⟨c.val (s e) - c.val (d e), sub_ne_zero.mpr (c.property e)⟩,
   c.val, fun _ => rfl⟩

/-- Fixing the root color kills precisely the translation freedom. -/
def properEquiv (r : V) (hc : Connected s d r) : Proper s d ≃ K × Exact s d :=
  Equiv.ofBijective (fun c => (c.val r, gradient s d c)) (by
    constructor
    · intro c b h
      have hr : c.val r = b.val r := congrArg Prod.fst h
      apply Subtype.ext
      apply funext
      apply hc (fun v => c.val v = b.val v) hr
      intro e
      have he : c.val (s e) - c.val (d e) = b.val (s e) - b.val (d e) :=
        congrArg (fun p : K × Exact s d => (p.2.val e).val) h
      rw [← sub_eq_zero, ← sub_eq_zero (a := c.val (d e)),
          sub_eq_sub_iff_sub_eq_sub.mp he]
    · rintro ⟨a, f⟩
      obtain ⟨c, h⟩ := f.property
      let b (v : V) := c v + (a - c r)
      have hb (e : E) : b (s e) - b (d e) = (f.val e).val :=
        (add_sub_add_right_eq_sub _ _ _).trans (h e).symm
      have hp (e : E) : b (s e) ≠ b (d e) :=
        sub_ne_zero.mp (by rw [hb]; exact (f.val e).property)
      exact ⟨⟨b, hp⟩, Prod.ext (add_sub_cancel _ _)
        (Subtype.ext (funext fun e => Subtype.ext (hb e)))⟩)

theorem card_proper_eq_four_mul_exact [Finite E] (r : V) (hc : Connected s d r) :
    Nat.card (Proper s d) = 4 * Nat.card (Exact s d) := by
  rw [Nat.card_congr (properEquiv s d r hc), Nat.card_prod, card_K]

/-! ## Triangles with arbitrary edge orientations -/

def Joins (e : E) (x y : V) : Prop :=
  (s e = x ∧ d e = y) ∨ (s e = y ∧ d e = x)

def Triangles : Prop := ∀ i, ∃ x y z,
  Joins s d (t i 0) x y ∧ Joins s d (t i 1) y z ∧ Joins s d (t i 2) z x

theorem sub_symm : ∀ x y : K, x - y = y - x := by decide

theorem sub_of_joins (c : V → K) {e : E} {x y : V} (h : Joins s d e x y) :
    c (s e) - c (d e) = c x - c y := by
  rcases h with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
  · rfl
  · exact sub_symm _ _

/-- Telescoping around each triangle, independent of edge orientations. -/
def exactToFlow (ht : Triangles t s d) (f : Exact s d) : Flow t :=
  ⟨f.val, fun i => by
    obtain ⟨c, h⟩ := f.property
    obtain ⟨x, y, z, hxy, hyz, hzx⟩ := ht i
    rw [h, h, h, sub_of_joins s d c hxy, sub_of_joins s d c hyz,
      sub_of_joins s d c hzx, sub_add_sub_cancel, sub_add_sub_cancel, sub_self]⟩

def properToTait (ht : Triangles t s d) (c : Proper s d) : Tait t :=
  flowEquivTait t (exactToFlow t s d ht (gradient s d c))

theorem exactToFlow_injective (ht : Triangles t s d) :
    Function.Injective (exactToFlow t s d ht) :=
  fun _ _ h => Subtype.ext (congrArg (fun f : Flow t => f.val) h)

theorem card_proper_le_four_mul_tait [Finite E] (r : V) (hc : Connected s d r)
    (ht : Triangles t s d) : Nat.card (Proper s d) ≤ 4 * Nat.card (Tait t) := by
  rw [card_proper_eq_four_mul_exact s d r hc, ← card_flow_eq_card_tait]
  exact Nat.mul_le_mul_left _ (Nat.card_le_card_of_injective _ (exactToFlow_injective t s d ht))

/-- The inverse integrates a Tait coloring with a prescribed root color. -/
def properEquivTait (r : V) (hc : Connected s d r) (ht : Triangles t s d)
    (hi : ∀ f : Flow t, IsExact s d f.val) : Proper s d ≃ K × Tait t :=
  let e : Exact s d ≃ Flow t := Equiv.ofBijective _
    ⟨exactToFlow_injective t s d ht, fun f => ⟨⟨f.val, hi f⟩, rfl⟩⟩
  (properEquiv s d r hc).trans ((Equiv.refl K).prodCongr (e.trans (flowEquivTait t)))

theorem properEquivTait_apply (r : V) (hc : Connected s d r) (ht : Triangles t s d)
    (hi : ∀ f : Flow t, IsExact s d f.val) (c : Proper s d) :
    properEquivTait t s d r hc ht hi c = (c.val r, properToTait t s d ht c) := rfl

/-- Equality needs the reverse implication: all local flows integrate. -/
theorem card_proper_eq_four_mul_tait [Finite E] (r : V) (hc : Connected s d r)
    (ht : Triangles t s d) (hi : ∀ f : Flow t, IsExact s d f.val) :
    Nat.card (Proper s d) = 4 * Nat.card (Tait t) := by
  rw [Nat.card_congr (properEquivTait t s d r hc ht hi), Nat.card_prod, card_K]

/-! ## A combinatorial certificate for the reverse direction

A closed walk bounds modulo two when adding a list of triangular faces
leaves every edge paired. This criterion only mentions incidences, not
colors or potentials. No assumption about the genus is built into it.
-/

/-- Undirected walks generated by oriented edges, reversal and composition. -/
inductive Walk : V → V → List E → Prop where
  | nil (x : V) : Walk x x []
  | edge (e : E) : Walk (s e) (d e) [e]
  | append {x y z : V} {a b : List E} : Walk x y a → Walk y z b → Walk x z (a ++ b)
  | reverse {x y : V} {a : List E} : Walk x y a → Walk y x a.reverse

theorem walks_to_root (r : V) (hc : Connected s d r) (v : V) :
    ∃ a, Walk s d v r a := by
  refine hc (fun x => ∃ a, Walk s d x r a) ⟨[], .nil _⟩ ?_ v
  intro e
  constructor
  · rintro ⟨a, ha⟩
    exact ⟨_, .append (.reverse (.edge e)) ha⟩
  · rintro ⟨a, ha⟩
    exact ⟨_, .append (.edge e) ha⟩

def total (f : E → NZ) (a : List E) : K := (a.map fun e => (f e).val).sum

theorem total_append (f : E → NZ) (a b : List E) :
    total f (a ++ b) = total f a + total f b := by
  rw [total, List.map_append, List.sum_append]; rfl

theorem total_reverse (f : E → NZ) (a : List E) : total f a.reverse = total f a := by
  rw [total, List.map_reverse, List.sum_reverse]; rfl

theorem total_single (f : E → NZ) (e : E) : total f [e] = (f e).val := by
  simp [total]

theorem total_of_potential {f : E → NZ} {c : V → K}
    (hf : ∀ e, (f e).val = c (s e) - c (d e)) {x y : V} {a : List E}
    (hw : Walk s d x y a) : total f a = c x - c y := by
  induction hw with
  | nil => simp [total]
  | edge e => rw [total_single, hf]
  | append _ _ ih₁ ih₂ => rw [total_append, ih₁, ih₂, sub_add_sub_cancel]
  | reverse _ ih => rw [total_reverse, ih, sub_symm]

theorem neg_self_K : ∀ x : K, -x = x := by decide

/-- One consistency test per edge suffices. A typical choice for `p v` is
an edge list from `v` to a common root in a spanning tree. -/
theorem exact_of_path_totals (p : V → List E) (f : E → NZ)
    (h : ∀ e, total f ([e] ++ p (d e) ++ (p (s e)).reverse) = 0) : IsExact s d f := by
  refine ⟨fun v => total f (p v), fun e => ?_⟩
  have he := h e
  rw [total_append, total_append, total_single, total_reverse, add_eq_zero_iff_eq_neg,
    neg_self_K] at he
  exact eq_sub_iff_add_eq.mpr he

/-- Integrate along paths to the root. Vanishing on closed walks proves
consistency, including for loops and parallel edges. -/
theorem exact_iff_closed (r : V) (hc : Connected s d r) (f : E → NZ) :
    IsExact s d f ↔ ∀ v a, Walk s d v v a → total f a = 0 := by
  constructor
  · rintro ⟨c, h⟩ v a hw
    rw [total_of_potential s d h hw, sub_self]
  · intro h
    let p (v : V) := Classical.choose (walks_to_root s d r hc v)
    have hp (v : V) : Walk s d v r (p v) := Classical.choose_spec (walks_to_root s d r hc v)
    refine exact_of_path_totals s d p f (fun e => ?_)
    have step : Walk s d (s e) (d e) [e] := .edge e
    exact h _ _ ((step.append (hp (d e))).append (hp (s e)).reverse)

def faceEdges (i : I) : List E := [t i 0, t i 1, t i 2]

/-- `a` plus the chosen face boundaries has even multiplicity at each edge.
The list `pairs` witnesses the multiplicities without needing decidable equality. -/
def Bounds (a : List E) : Prop :=
  ∃ (faces : List I) (pairs : List E),
    (a ++ faces.flatMap (faceEdges t)).Perm (pairs ++ pairs)

def CyclesGenerated : Prop := ∀ v a, Walk s d v v a → Bounds t a

theorem total_faces (f : Flow t) (faces : List I) :
    total f.val (faces.flatMap (faceEdges t)) = 0 := by
  induction faces with
  | nil => simp [total]
  | cons i _ ih =>
    rw [List.flatMap_cons, total_append, ih, add_zero]
    simpa [total, faceEdges, add_assoc] using f.property i

theorem total_of_bounds (f : Flow t) {a : List E} (h : Bounds t a) :
    total f.val a = 0 := by
  obtain ⟨faces, pairs, hperm⟩ := h
  have he : total f.val (a ++ faces.flatMap (faceEdges t)) = total f.val (pairs ++ pairs) :=
    (hperm.map (fun e => (f.val e).val)).sum_eq
  rw [total_append, total_faces, add_zero, total_append] at he
  exact he.trans (add_eq_zero_iff_eq_neg.mpr (neg_self_K _).symm)

theorem flow_isExact (r : V) (hc : Connected s d r) (hg : CyclesGenerated t s d)
    (f : Flow t) : IsExact s d f.val :=
  (exact_iff_closed s d r hc f.val).mpr fun v a hw => total_of_bounds t f (hg v a hw)

/-- The dual count identity under a purely combinatorial cycle-generation
hypothesis. Proving that a given embedding supplies this hypothesis is separate. -/
theorem card_proper_eq_four_mul_tait_of_cycles [Finite E] (r : V) (hc : Connected s d r)
    (ht : Triangles t s d) (hg : CyclesGenerated t s d) :
    Nat.card (Proper s d) = 4 * Nat.card (Tait t) :=
  card_proper_eq_four_mul_tait t s d r hc ht (flow_isExact t s d r hc hg)

/-- Finite alternative to checking *all* closed walks: for each edge,
pair the edges of its indicated circuit after adding some face boundaries.
The path lists need not themselves be certified as walks. -/
theorem card_proper_eq_four_mul_tait_of_paths [Finite E] (r : V) (hc : Connected s d r)
    (ht : Triangles t s d) (p : V → List E)
    (hp : ∀ e, Bounds t ([e] ++ p (d e) ++ (p (s e)).reverse)) :
    Nat.card (Proper s d) = 4 * Nat.card (Tait t) :=
  card_proper_eq_four_mul_tait t s d r hc ht fun f =>
    exact_of_path_totals s d p f.val fun e => total_of_bounds t f (hp e)

end NCV.TaitX
