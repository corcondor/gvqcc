import Mathlib.RingTheory.Polynomial.Eisenstein.Basic
import Mathlib.RingTheory.Polynomial.UniqueFactorization
import Mathlib.Algebra.Polynomial.RingDivision
import Mathlib.Data.Fintype.EquivFin

/-!
# An irreducible polynomial for finite rooted trees

In `ℚ[y][x]`, plant a forest by sending its product `p` to `y + x*p`.
Reduction modulo `y` gives a pure power of `x`; the constant coefficient
is exactly `y`. Thus every planted tree gives an Eisenstein polynomial.
Unique factorization recovers the children, with multiplicity but without
order. `Tree` uses finite index sets for children and `Iso` permits a fresh
bijection of those sets at every vertex.
-/

namespace NCV.ForestX
open Polynomial
noncomputable section

/-- The inner `X` denotes `y`, and the outer `X` denotes `x`. -/
abbrev B := Polynomial (Polynomial ℚ)

/-- Add a common root above a forest. -/
def plant (p : B) : B := C X + X * p

@[simp] theorem plant_coeff_zero (p : B) : (plant p).coeff 0 = X := by
  simp [plant, coeff_X_mul_zero]

theorem plant_monic {p : B} (h : p.Monic) : (plant p).Monic := by
  apply (monic_X.mul h).add_of_right
  apply degree_C_le.trans_lt
  apply natDegree_pos_iff_degree_pos.mp
  rw [natDegree_X_mul h.ne_zero]
  exact Nat.succ_pos _

theorem plant_injective : Function.Injective plant := by
  intro p q h
  exact mul_left_cancel₀ X_ne_zero (add_left_cancel h)

/-- Eisenstein at `(y)` in a form requiring only the reduction and the
constant coefficient. Monicity ensures reduction preserves the degree. -/
theorem irreducible_of_reduction {p : B} {n : ℕ} (hm : p.Monic)
    (hr : p.map constantCoeff = X ^ (n + 1)) (hc : p.coeff 0 = X) : Irreducible p := by
  have hd : p.natDegree = n + 1 := by
    rw [← hm.natDegree_map (constantCoeff : ℚ[X] →+* ℚ), hr, natDegree_X_pow]
  have hp : (Ideal.span {(X : ℚ[X])}).IsPrime :=
    (Ideal.span_singleton_prime X_ne_zero).mpr prime_X
  refine IsEisensteinAt.irreducible ?_ hp hm.isPrimitive (hd.symm ▸ Nat.succ_pos n)
  apply hm.isEisensteinAt_of_mem_of_not_mem hp.ne_top
  · intro k hk
    rw [Ideal.mem_span_singleton, X_dvd_iff]
    change constantCoeff (p.coeff k) = 0
    rw [← coeff_map, hr, coeff_X_pow, if_neg (ne_of_lt (hk.trans_eq hd))]
  · rw [hc, Ideal.span_singleton_pow, Ideal.mem_span_singleton]
    intro h
    have hdeg := natDegree_le_of_dvd h X_ne_zero
    simp at hdeg

theorem plant_reduction {p : B} {n : ℕ} (hr : p.map constantCoeff = X ^ n) :
    (plant p).map constantCoeff = X ^ (n + 1) := by
  have h0 : constantCoeff (X : ℚ[X]) = 0 := coeff_X_zero
  rw [plant, Polynomial.map_add, Polynomial.map_C, h0, map_zero, zero_add,
    Polynomial.map_mul, Polynomial.map_X, hr, pow_succ']

/-- The algebraic planting step applies also to the empty forest (`p = 1`). -/
theorem plant_irreducible {p : B} {n : ℕ} (hm : p.Monic)
    (hr : p.map constantCoeff = X ^ n) : Irreducible (plant p) :=
  irreducible_of_reduction (plant_monic hm) (plant_reduction hr) (plant_coeff_zero p)

/-- The child polynomials may be any monic polynomials reducing to powers of `x`. -/
theorem plant_prod_irreducible {ι : Type*} [Fintype ι] {f : ι → B} {d : ι → ℕ}
    (hm : ∀ i, (f i).Monic) (hr : ∀ i, (f i).map constantCoeff = X ^ d i) :
    Irreducible (plant (∏ i, f i)) := by
  apply plant_irreducible (n := ∑ i, d i) (monic_prod_of_monic _ _ fun i _ => hm i)
  rw [Polynomial.map_prod]
  simp_rw [hr, Finset.prod_pow_eq_pow_sum]

/-- A finite rooted tree, presented with numbered children. -/
inductive Tree where
  | node {n : ℕ} (children : Fin n → Tree) : Tree

/-- Rooted isomorphism disregards the numbering of children at each node. -/
inductive Iso : Tree → Tree → Prop where
  | node {m n : ℕ} {a : Fin m → Tree} {b : Fin n → Tree}
      (e : Fin m ≃ Fin n) (h : ∀ i, Iso (a i) (b (e i))) : Iso (.node a) (.node b)

/-- The invariant `y + x * ∏ child, poly child`. -/
def poly : Tree → B
  | .node a => plant (∏ i, poly (a i))

def Tree.leaf : Tree := .node (n := 0) Fin.elim0

@[simp] theorem poly_leaf : poly Tree.leaf = C X + X := by
  simp [Tree.leaf, poly, plant]

@[simp] theorem poly_coeff_zero (t : Tree) : (poly t).coeff 0 = X := by
  cases t with
  | node a => exact plant_coeff_zero _

/-- The unshifted rooted invariant `F`, so that `poly t = y + F t`. -/
def rooted (t : Tree) : B := poly t - C X

theorem poly_eq_add_rooted (t : Tree) : poly t = C X + rooted t := by
  rw [rooted, add_sub_cancel]

theorem rooted_node {n : ℕ} (a : Fin n → Tree) :
    rooted (.node a) = X * ∏ i, (C X + rooted (a i)) := by
  simp_rw [← poly_eq_add_rooted]
  rw [rooted, poly, plant, add_sub_cancel_left]

/-- Vertex count. -/
def vertices : Tree → ℕ
  | .node a => (∑ i, vertices (a i)) + 1

theorem poly_monic (t : Tree) : (poly t).Monic := by
  induction t with
  | node a ih => exact plant_monic (monic_prod_of_monic _ _ fun i _ => ih i)

theorem poly_reduction (t : Tree) : (poly t).map constantCoeff = X ^ vertices t := by
  induction t with
  | node a ih =>
    rw [poly, vertices]
    apply plant_reduction
    rw [Polynomial.map_prod]
    simp_rw [ih, Finset.prod_pow_eq_pow_sum]

theorem poly_natDegree (t : Tree) : (poly t).natDegree = vertices t := by
  rw [← (poly_monic t).natDegree_map (constantCoeff : ℚ[X] →+* ℚ), poly_reduction, natDegree_X_pow]

theorem poly_natDegree_pos (t : Tree) : 0 < (poly t).natDegree := by
  rw [poly_natDegree]
  cases t with
  | node a => exact Nat.succ_pos _

theorem poly_irreducible (t : Tree) : Irreducible (poly t) := by
  cases t with
  | node a =>
    rw [poly]
    exact plant_prod_irreducible (fun i => poly_monic (a i)) (fun i => poly_reduction (a i))

section Factorization

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- Equal multisets induce a bijection on the *indices*, even when some
factors occur repeatedly. Match each fiber independently by cardinality. -/
private theorem match_indices {α : Type*} {f : ι → α} {g : κ → α}
    (h : Finset.univ.val.map f = Finset.univ.val.map g) :
    ∃ e : ι ≃ κ, ∀ i, f i = g (e i) := by
  classical
  have hc (a : α) : Fintype.card {i // f i = a} = Fintype.card {j // g j = a} := by
    have he := congrArg (Multiset.count a) h
    rw [Multiset.count_map, Multiset.count_map, ← Finset.filter_val, ← Finset.filter_val] at he
    rw [Fintype.card_subtype, Fintype.card_subtype]
    simpa only [eq_comm (a := a)] using he
  let E := fun a => Fintype.equivOfCardEq (hc a)
  exact ⟨Equiv.ofFiberEquiv E, fun i => (Equiv.ofFiberEquiv_map E i).symm⟩

/-- Uniqueness of factorization with unit ambiguity removed by monicity. -/
theorem match_factors {f : ι → B} {g : κ → B}
    (hf : ∀ i, (f i).Monic) (hg : ∀ j, (g j).Monic)
    (hi : ∀ i, Irreducible (f i)) (hj : ∀ j, Irreducible (g j))
    (h : ∏ i, f i = ∏ j, g j) : ∃ e : ι ≃ κ, ∀ i, f i = g (e i) := by
  have hr : Multiset.Rel Associated (Finset.univ.val.map f) (Finset.univ.val.map g) := by
    have ha : Associated (∏ i, f i) (∏ j, g j) := h ▸ Associated.refl _
    refine UniqueFactorizationMonoid.factors_unique ?_ ?_ ha
    · intro p hp
      obtain ⟨i, _, rfl⟩ := Multiset.mem_map.mp hp
      exact hi i
    · intro p hp
      obtain ⟨j, _, rfl⟩ := Multiset.mem_map.mp hp
      exact hj j
  apply match_indices
  rw [← Multiset.rel_eq, Multiset.rel_map]
  exact (Multiset.rel_map.mp hr).mono fun i _ j _ hij =>
    eq_of_monic_of_associated (hf i) (hg j) hij

/-- The product recovers the child polynomials with multiplicities. -/
theorem match_children {a : ι → Tree} {b : κ → Tree}
    (h : ∏ i, poly (a i) = ∏ j, poly (b j)) :
    ∃ e : ι ≃ κ, ∀ i, poly (a i) = poly (b (e i)) :=
  match_factors (fun i => poly_monic (a i)) (fun j => poly_monic (b j))
    (fun i => poly_irreducible (a i)) (fun j => poly_irreducible (b j)) h

end Factorization

theorem Iso.poly_eq {s t : Tree} (h : Iso s t) : poly s = poly t := by
  induction h with
  | node e _ ih =>
    rw [poly, poly]
    exact congrArg plant (Fintype.prod_equiv e _ _ ih)

theorem iso_of_poly_eq {s t : Tree} (h : poly s = poly t) : Iso s t := by
  induction s generalizing t with
  | node a ih =>
    cases t with
    | node b =>
      rw [poly, poly] at h
      obtain ⟨e, he⟩ := match_children (plant_injective h)
      exact .node e (fun i => ih i (he i))

/-- Completeness of the polynomial for finite unordered rooted trees. -/
theorem poly_eq_iff_iso {s t : Tree} : poly s = poly t ↔ Iso s t :=
  ⟨iso_of_poly_eq, Iso.poly_eq⟩

theorem rooted_eq_iff_iso {s t : Tree} : rooted s = rooted t ↔ Iso s t := by
  rw [← poly_eq_iff_iso, poly_eq_add_rooted s, poly_eq_add_rooted t, add_right_inj]

/-- The corresponding invariant of unordered forests, including the empty forest. -/
theorem forest_eq_iff {ι κ : Type*} [Fintype ι] [Fintype κ] (a : ι → Tree) (b : κ → Tree) :
    (∏ i, poly (a i)) = (∏ j, poly (b j)) ↔ ∃ e : ι ≃ κ, ∀ i, Iso (a i) (b (e i)) := by
  constructor
  · intro h
    obtain ⟨e, he⟩ := match_children h
    exact ⟨e, fun i => iso_of_poly_eq (he i)⟩
  · rintro ⟨e, he⟩
    exact Fintype.prod_equiv e _ _ fun i => (he i).poly_eq

end
end NCV.ForestX
