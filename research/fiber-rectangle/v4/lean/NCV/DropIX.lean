import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Fintype.BigOperators

/-!
# Dimension drop for a layered alternating gate

Each layer uses one common bilinear map and the first remaining message as
pivot. The map may change at every layer. We bound the dimension of the
actual span, then specialize to alternating two-terminal messages on `q` colors.
-/

noncomputable section
namespace NCV.DropIX
open Module

variable (K V : Type*) [Field K] [AddCommGroup V] [Module K V]

/-- A bilinear gate vanishing on the diagonal. -/
abbrev Gate := {B : V →ₗ[K] V →ₗ[K] V // ∀ x, B x x = 0}

variable {V}

/-- Repetitions in the list of messages do not affect the span. -/
def space (xs : List V) : Submodule K V := Submodule.span K {x | x ∈ xs}

lemma mem_space {x : V} {xs : List V} (hx : x ∈ xs) : x ∈ space K xs :=
  Submodule.subset_span hx

lemma space_eq_bot {xs : List V} (h : ∀ x ∈ xs, x = 0) : space K xs = ⊥ := by
  apply le_bot_iff.mp
  apply Submodule.span_le.mpr
  intro x hx
  rw [h x hx]
  exact Submodule.zero_mem _

variable {K}

/-- Consume the pivot, applying the same gate to every other message. -/
def layer (B : Gate K V) : List V → List V
  | [] => []
  | p :: xs => xs.map (B.val p)

/-- Gates are listed in chronological order. -/
def run : List (Gate K V) → List V → List V
  | [], xs => xs
  | B :: Bs, xs => run Bs (layer B xs)

@[simp] lemma length_layer (B : Gate K V) (xs : List V) :
    (layer B xs).length = xs.length - 1 := by
  cases xs <;> simp [layer]

@[simp] theorem length_run (Bs : List (Gate K V)) (xs : List V) :
    (run Bs xs).length = xs.length - Bs.length := by
  induction Bs generalizing xs with
  | nil => simp [run]
  | cons B Bs ih => rw [run, ih, length_layer, List.length_cons, Nat.sub_sub, Nat.add_comm 1]

/-- A zero pivot annihilates the whole layer, regardless of the other inputs. -/
theorem layer_zero (B : Gate K V) (xs : List V) :
    layer B (0 :: xs) = List.replicate xs.length 0 := by
  apply List.eq_replicate_iff.mpr
  constructor
  · simp
  · intro x hx
    obtain ⟨y, _, rfl⟩ := List.mem_map.mp hx
    simp

variable [FiniteDimensional K V]

/-- In the nonzero case, the restricted map has the pivot in its kernel.
Subtraction is truncated, so the estimate also covers a zero-dimensional span. -/
theorem finrank_layer_le (B : Gate K V) (xs : List V) :
    finrank K (space K (layer B xs)) ≤ finrank K (space K xs) - 1 := by
  cases xs with
  | nil =>
    rw [layer, space_eq_bot K (xs := ([] : List V)) (by simp), finrank_bot]
  | cons p xs =>
    by_cases hp : p = 0
    · subst p
      have h := space_eq_bot K (List.eq_replicate_iff.mp (layer_zero B xs)).2
      rw [h, finrank_bot]
      exact Nat.zero_le _
    let U := space K (p :: xs)
    let f : U →ₗ[K] V := (B.val p).domRestrict U
    have hsub : space K (layer B (p :: xs)) ≤ LinearMap.range f := by
      apply Submodule.span_le.mpr
      intro x hx
      obtain ⟨y, hy, rfl⟩ := List.mem_map.mp hx
      exact ⟨⟨y, mem_space K (List.mem_cons_of_mem p hy)⟩, rfl⟩
    have hk : 1 ≤ finrank K (LinearMap.ker f) := by
      apply Submodule.one_le_finrank_iff.mpr
      intro he
      let u : U := ⟨p, mem_space K List.mem_cons_self⟩
      have hu : u ∈ LinearMap.ker f := LinearMap.mem_ker.mpr (B.property p)
      rw [he, Submodule.mem_bot] at hu
      exact hp (congrArg Subtype.val hu)
    refine (Submodule.finrank_mono hsub).trans ?_
    change finrank K (LinearMap.range f) ≤ finrank K U - 1
    have h := f.finrank_range_add_finrank_ker
    omega

/-- The bound applies equally to any prefix of the chosen sequence of gates. -/
theorem finrank_run_le (Bs : List (Gate K V)) (xs : List V) :
    finrank K (space K (run Bs xs)) ≤ finrank K (space K xs) - Bs.length := by
  induction Bs generalizing xs with
  | nil => simp [run]
  | cons B Bs ih =>
    rw [run, List.length_cons]
    refine (ih (layer B xs)).trans ?_
    have h := finrank_layer_le B xs
    omega

/-- Once the original span is exhausted, every surviving message is zero. -/
theorem run_eq_replicate (Bs : List (Gate K V)) (xs : List V)
    (h : finrank K (space K xs) ≤ Bs.length) :
    run Bs xs = List.replicate (xs.length - Bs.length) 0 := by
  have hr := finrank_run_le Bs xs
  rw [Nat.sub_eq_zero_of_le h] at hr
  have hz := Submodule.finrank_eq_zero.mp (Nat.eq_zero_of_le_zero hr)
  apply List.eq_replicate_iff.mpr
  refine ⟨length_run Bs xs, fun x hx => ?_⟩
  exact (Submodule.eq_bot_iff _).mp hz x (mem_space K hx)

/-- Only the initial span needs dimension at most `m`. Subsequent messages
need not stay in that subspace. -/
theorem run_eq_singleton_zero_of_span {m : ℕ} (Bs : List (Gate K V)) (xs : List V)
    (hs : finrank K (space K xs) ≤ m) (hB : Bs.length = m) (hx : xs.length = m + 1) :
    run Bs xs = [0] := by
  have h : finrank K (space K xs) ≤ Bs.length := hs.trans_eq hB.symm
  rw [run_eq_replicate Bs xs h, hB, hx, Nat.add_sub_cancel_left, List.replicate_one]

/-- In dimension at most `d`, `d` layers on `d+1` inputs leave exactly `[0]`. -/
theorem run_eq_singleton_zero {d : ℕ} (Bs : List (Gate K V)) (xs : List V)
    (hd : finrank K V ≤ d) (hB : Bs.length = d) (hx : xs.length = d + 1) :
    run Bs xs = [0] :=
  run_eq_singleton_zero_of_span Bs xs ((space K xs).finrank_le.trans hd) hB hx

section Pairs

variable (K) (q : ℕ)

/-- Alternating two-terminal messages. The zero diagonal is explicit so this
space also works in characteristic two. -/
def skew : Submodule K (Fin q → Fin q → K) where
  carrier := {f | (∀ i, f i i = 0) ∧ ∀ i j, f i j = -f j i}
  zero_mem' := by simp
  add_mem' := by
    intro f g hf hg
    refine ⟨fun i => by simp [hf.1 i, hg.1 i], fun i j => ?_⟩
    simp only [Pi.add_apply]
    rw [hf.2 i j, hg.2 i j, neg_add]
  smul_mem' := by
    intro a f hf
    refine ⟨fun i => by simp [hf.1 i], fun i j => ?_⟩
    simp only [Pi.smul_apply]
    rw [hf.2 i j, smul_neg]

/-- A column `j` and a row strictly below `j` in the order on indices. -/
abbrev Upper := Σ j : Fin q, Fin j.val

theorem card_upper : Fintype.card (Upper q) = q.choose 2 := by
  simp only [Upper, Fintype.card_sigma, Fintype.card_fin]
  rw [Fin.sum_univ_eq_sum_range (fun i => i), Finset.sum_range_id, Nat.choose_two_right]

/-- Read off the strict upper triangle. -/
def restrictUpper : skew K q →ₗ[K] (Upper q → K) where
  toFun f p := f.val (p.2.castLE p.1.isLt.le) p.1
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

theorem restrictUpper_bijective : Function.Bijective (restrictUpper K q) := by
  constructor
  · intro f g h
    have hu (i j : Fin q) (hij : i < j) : f.val i j = g.val i j :=
      congrFun h ⟨j, ⟨i.val, hij⟩⟩
    apply Subtype.ext
    funext i j
    rcases lt_trichotomy i j with hij | rfl | hji
    · exact hu i j hij
    · rw [f.property.1 i, g.property.1 i]
    · rw [f.property.2 i j, g.property.2 i j, hu j i hji]
  · intro y
    let f (i j : Fin q) := if h : i < j then y ⟨j, ⟨i.val, h⟩⟩
      else if h : j < i then -y ⟨i, ⟨j.val, h⟩⟩ else 0
    have hf : f ∈ skew K q := by
      refine ⟨fun i => by simp [f], fun i j => ?_⟩
      rcases lt_trichotomy i j with hij | rfl | hji
      · simp [f, hij, not_lt_of_ge hij.le]
      · simp [f]
      · simp [f, hji, not_lt_of_ge hji.le]
    refine ⟨⟨f, hf⟩, ?_⟩
    funext ⟨j, i⟩
    change f (i.castLE j.isLt.le) j = y ⟨j, i⟩
    have hij : i.castLE j.isLt.le < j := i.isLt
    exact dif_pos hij

theorem finrank_skew : finrank K (skew K q) = q.choose 2 := by
  rw [(LinearEquiv.ofBijective _ (restrictUpper_bijective K q)).finrank_eq,
    Module.finrank_pi, card_upper]

/-- At `q` colors, `choose q 2` layers suffice, including when `q < 2`. -/
theorem skew_run_eq_singleton_zero (Bs : List (Gate K (skew K q))) (xs : List (skew K q))
    (hB : Bs.length = q.choose 2) (hx : xs.length = q.choose 2 + 1) :
    run Bs xs = [0] :=
  run_eq_singleton_zero Bs xs (finrank_skew K q).le hB hx

end Pairs
end NCV.DropIX
