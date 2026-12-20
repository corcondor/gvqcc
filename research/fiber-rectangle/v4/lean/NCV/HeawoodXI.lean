import Mathlib.Data.ZMod.Basic
import Mathlib.GroupTheory.Perm.Cycle.Type

/-!
# Heawood labellings and the Euler obstruction

The incidence graph uses the difference set `{0,1,3}` in `ZMod 7`. A locally
injective labelling suffices: it need not be globally injective or surjective.
Faces below are cycles of a permutation of darts, not necessarily simple cycles
of vertices. No passage from a topological embedding to such data is assumed
as a theorem here.
-/

namespace NCV.HeawoodXI

abbrev Offset (x : ZMod 7) : Prop := x = 0 ∨ x = 1 ∨ x = 3

/-- Point `i` lies on line `j`. -/
abbrev Inc (i j : ZMod 7) : Prop := Offset (i - j)

private theorem through_zero : ∀ d : ZMod 7, d ≠ 0 → ∃ t : ZMod 7,
    Offset (-t) ∧ Offset (d - t) ∧ ∀ u : ZMod 7, Offset (-u) → Offset (d - u) → u = t := by
  decide +kernel

/-- Translate the first point to zero before checking the difference table. -/
theorem unique_common_line {i k : ZMod 7} (h : i ≠ k) : ∃! j, Inc i j ∧ Inc k j := by
  obtain ⟨t, ht, ht', hu⟩ := through_zero (k - i) (sub_ne_zero.mpr h.symm)
  refine ⟨i + t, ⟨?_, ?_⟩, ?_⟩
  · simpa only [Inc, sub_add_eq_sub_sub, sub_self, zero_sub] using ht
  · simpa only [Inc, sub_add_eq_sub_sub] using ht'
  · rintro j ⟨hi, hk⟩
    have he := hu (j - i) (by rwa [neg_sub]) (by rwa [sub_sub_sub_cancel_right])
    rw [← he, add_sub_cancel]

inductive Vertex where
  | point (i : ZMod 7)
  | line (j : ZMod 7)

open Vertex

/-- Undirected Heawood adjacency. -/
def Adj : Vertex → Vertex → Prop
  | point i, line j | line j, point i => Inc i j
  | _, _ => False

def side : Vertex → ℕ
  | point _ => 0
  | line _ => 1

theorem Adj.side_sum {a b : Vertex} (h : Adj a b) : side a + side b = 1 := by
  cases a <;> cases b <;> simp_all [Adj, side]

private theorem rectangle {i j k l : ZMod 7}
    (h₁ : Inc i j) (h₂ : Inc k j) (h₃ : Inc k l) (h₄ : Inc i l) : i = k ∨ j = l := by
  by_cases h : i = k
  · exact .inl h
  · exact .inr ((unique_common_line h).unique ⟨h₁, h₂⟩ ⟨h₄, h₃⟩)

/-- A closed four-step walk must reverse direction somewhere. -/
theorem square_reverses {a b c d : Vertex}
    (hab : Adj a b) (hbc : Adj b c) (hcd : Adj c d) (hda : Adj d a) : a = c ∨ b = d := by
  cases a <;> cases b <;> cases c <;> cases d <;> simp [Adj] at *
  · exact rectangle hab hbc hcd hda
  · exact (rectangle hab hda hcd hbc).symm

/-- Only indices `0,...,n` are used; the two endpoints are equal. -/
theorem closed_walk_even (w : ℕ → Vertex) {n : ℕ} (hclose : w n = w 0)
    (hstep : ∀ i < n, Adj (w i) (w (i + 1))) : Even n := by
  have parity (i : ℕ) (hi : i ≤ n) : (side (w i) + side (w 0)) % 2 = i % 2 := by
    induction i with
    | zero => omega
    | succ i ih =>
      have := (hstep i hi).side_sum
      specialize ih (by omega)
      omega
  have := parity n le_rfl
  rw [hclose] at this
  rw [Nat.even_iff]
  omega

/-- In fact no non-backtracking condition is needed across the closing seam. -/
theorem six_le_closed_walk (w : ℕ → Vertex) {n : ℕ} (hn : 0 < n) (hclose : w n = w 0)
    (hstep : ∀ i < n, Adj (w i) (w (i + 1)))
    (hred : ∀ i, i + 2 ≤ n → w i ≠ w (i + 2)) : 6 ≤ n := by
  have hev := Nat.even_iff.mp (closed_walk_even w hclose hstep)
  by_contra h
  rcases (show n = 2 ∨ n = 4 by omega) with rfl | rfl
  · exact hred 0 le_rfl hclose.symm
  · have hlast : Adj (w 3) (w 0) := hclose ▸ hstep 3 (by decide)
    exact (square_reverses (hstep 0 (by decide)) (hstep 1 (by decide))
      (hstep 2 (by decide)) hlast).elim (hred 0 (by decide)) (hred 1 (by decide))

/-! ## The three possible target labels -/

abbrev Direction := {x : ZMod 7 // Offset x}

theorem card_direction : Fintype.card Direction = 3 := by decide

def target : Vertex → Direction → Vertex
  | point i, k => line (i - k.val)
  | line j, k => point (k.val + j)

theorem target_injective (a : Vertex) : Function.Injective (target a) := by
  intro k l h
  apply Subtype.ext
  cases a <;> simpa [target] using h

theorem adj_iff_target (a b : Vertex) : Adj a b ↔ ∃ k, target a k = b := by
  constructor
  · intro h
    cases a <;> cases b <;> simp only [Adj] at h
    · exact ⟨⟨_, h⟩, congrArg line (sub_sub_cancel _ _)⟩
    · exact ⟨⟨_, h⟩, congrArg point (sub_add_cancel _ _)⟩
  · rintro ⟨k, rfl⟩
    cases a <;> simpa only [target, Adj, Inc, sub_sub_cancel, add_sub_cancel_right] using k.property

/-! ## Projection along a locally injective map -/

open Equiv Equiv.Perm

/-- `rev` pairs opposite darts. The labels of the targets of distinct darts
out of any one vertex must be distinct. -/
structure DartLabelling (D V : Type*) where
  src : D → V
  rev : Perm D
  invol : Function.Involutive rev
  label : V → Vertex
  adjacent : ∀ d, Adj (label (src d)) (label (src (rev d)))
  local_inj : ∀ {d e}, src d = src e → label (src (rev d)) = label (src (rev e)) → d = e

namespace DartLabelling

variable {D V : Type*} (G : DartLabelling D V) {φ : Perm D}

/-- At a vertex the facial successor leaves on a dart other than the reverse. -/
structure Follows (φ : Perm D) : Prop where
  joins : ∀ d, G.src (φ d) = G.src (G.rev d)
  turns : ∀ d, φ d ≠ G.rev d

theorem projected_step (hφ : G.Follows φ) (d : D) :
    Adj (G.label (G.src d)) (G.label (G.src (φ d))) := by
  rw [hφ.joins]
  exact G.adjacent d

theorem projected_turn (hφ : G.Follows φ) (d : D) :
    G.label (G.src d) ≠ G.label (G.src (φ (φ d))) := by
  intro h
  apply hφ.turns d
  apply G.local_inj (hφ.joins d)
  rw [G.invol, ← hφ.joins]
  exact h.symm

/-- Every positive return time, not only the least period, is at least six. -/
theorem six_le_return (hφ : G.Follows φ) (d : D) {n : ℕ} (hn : 0 < n)
    (hret : (φ ^ n) d = d) : 6 ≤ n := by
  apply six_le_closed_walk (fun i => G.label (G.src ((φ ^ i) d))) hn
  · simp only [hret, pow_zero, one_apply]
  · intro i _
    rw [pow_succ', mul_apply]
    exact G.projected_step hφ _
  · intro i _
    rw [pow_succ', pow_succ', mul_apply, mul_apply]
    exact G.projected_turn hφ _

/-! ## Counting cycles of the actual dart permutations -/

variable [Fintype D] [DecidableEq D]

private theorem sum_lengths (p : Perm D) (hp : ∀ d, p d ≠ d) :
    ∑ c ∈ p.cycleFactorsFinset, c.support.card = Fintype.card D := by
  have hs : p.support = Finset.univ := Finset.eq_univ_of_forall fun d => mem_support.mpr (hp d)
  change p.cycleType.sum = _
  rw [sum_cycleType, hs, Finset.card_univ]

theorem six_le_face_length (hφ : G.Follows φ) {c : Perm D} (hc : c ∈ φ.cycleFactorsFinset) :
    6 ≤ c.support.card := by
  obtain ⟨d, hd⟩ := (mem_cycleFactorsFinset_iff.mp hc).1.nonempty_support
  apply G.six_le_return hφ d (Finset.card_pos.mpr ⟨d, hd⟩)
  rw [cycle_is_cycleOf hd hc, ← pow_mod_card_support_cycleOf_self_apply, Nat.mod_self,
    pow_zero, one_apply]

/-- There are no omitted one-cycles: a single step cannot close. -/
theorem face_length_sum (hφ : G.Follows φ) :
    ∑ c ∈ φ.cycleFactorsFinset, c.support.card = Fintype.card D := by
  apply sum_lengths
  intro d hd
  have := G.six_le_return hφ d (n := 1) (by decide) (by rwa [pow_one])
  omega

theorem six_mul_faces_le_darts (hφ : G.Follows φ) :
    6 * φ.cycleFactorsFinset.card ≤ Fintype.card D := by
  rw [← G.face_length_sum hφ, mul_comm]
  calc
    _ = ∑ _c ∈ φ.cycleFactorsFinset, 6 := by simp
    _ ≤ _ := Finset.sum_le_sum fun _ hc => G.six_le_face_length hφ hc

/-- The cycles of reversal count the unoriented edges, each with two darts. -/
theorem twice_edges_eq_darts : 2 * G.rev.cycleFactorsFinset.card = Fintype.card D := by
  have hfree (d : D) : G.rev d ≠ d := by
    intro he
    have h := (G.adjacent d).side_sum
    rw [he] at h
    omega
  have hsq : G.rev ^ 2 = 1 := by
    rw [pow_two]
    exact Perm.ext G.invol
  have htwo (c : Perm D) (hc : c ∈ G.rev.cycleFactorsFinset) : c.support.card = 2 := by
    have hcyc := (mem_cycleFactorsFinset_iff.mp hc).1
    obtain ⟨d, hd⟩ := hcyc.nonempty_support
    have hdvd : c.support.card ∣ 2 := by
      rw [← hcyc.orderOf, cycle_is_cycleOf hd hc]
      exact (orderOf_cycleOf_dvd_orderOf G.rev d).trans (orderOf_dvd_of_pow_eq_one hsq)
    exact le_antisymm (Nat.le_of_dvd (by decide) hdvd) (one_lt_card_support_of_ne_one hcyc.ne_one)
  rw [← sum_lengths G.rev hfree, Finset.sum_congr rfl htwo]
  simp [mul_comm]

variable [Fintype V]

/-- Euler characteristic is nonpositive already at average degree at least
three. Both `F` and `E` are computed from permutations, not postulated counts. -/
theorem euler_bound (hφ : G.Follows φ) (hdeg : 3 * Fintype.card V ≤ Fintype.card D) :
    Fintype.card V + φ.cycleFactorsFinset.card ≤ G.rev.cycleFactorsFinset.card := by
  have := G.six_mul_faces_le_darts hφ
  have := G.twice_edges_eq_darts
  omega

/-- For cubic darts, a facial permutation cannot obey the sphere equation. -/
theorem no_spherical_euler (hφ : G.Follows φ) (hcubic : Fintype.card D = 3 * Fintype.card V) :
    2 + G.rev.cycleFactorsFinset.card ≠ Fintype.card V + φ.cycleFactorsFinset.card := by
  have := G.euler_bound hφ hcubic.ge
  omega

/-- Local surjectivity, supplementing the local injectivity of `DartLabelling`. -/
def IsCover : Prop :=
  ∀ v b, Adj (G.label v) b → ∃ d, G.src d = v ∧ G.label (G.src (G.rev d)) = b

omit [DecidableEq D] in
/-- Darts of a full cover are indexed by a vertex and one of three directions. -/
theorem cubic_of_cover (hcov : G.IsCover) : Fintype.card D = 3 * Fintype.card V := by
  obtain ⟨k, hk⟩ := Classical.axiomOfChoice fun d => (adj_iff_target _ _).mp (G.adjacent d)
  have hbij : Function.Bijective (fun d => (G.src d, k d)) := by
    constructor
    · intro d e he
      obtain ⟨hs, ht⟩ := Prod.mk.inj he
      apply G.local_inj hs
      rw [← hk, ← hk, hs, ht]
    · rintro ⟨v, t⟩
      obtain ⟨d, hs, ht⟩ := hcov v _ ((adj_iff_target _ _).mpr ⟨t, rfl⟩)
      refine ⟨d, Prod.ext hs (target_injective (G.label v) ?_)⟩
      change target (G.label v) (k d) = target (G.label v) t
      rw [← ht, ← hk, hs]
  rw [Fintype.card_of_bijective hbij, Fintype.card_prod, card_direction, mul_comm]

/-- No cubic count or facial length hypothesis needs to be supplied for a cover. -/
theorem no_cover_spherical_euler (hφ : G.Follows φ) (hcov : G.IsCover) :
    2 + G.rev.cycleFactorsFinset.card ≠ Fintype.card V + φ.cycleFactorsFinset.card :=
  G.no_spherical_euler hφ (G.cubic_of_cover hcov)

end DartLabelling
end NCV.HeawoodXI
