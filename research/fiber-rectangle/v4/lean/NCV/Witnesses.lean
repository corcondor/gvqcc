import NCV.TreeSeparation
import NCV.Certificates
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

/-!
For each n ≥ 8, produce edge lists with provably equal values of `Certificates.vector`
and prove that they cannot be related by ANY combination of a vertex permutation
and vertex switches. This file does not identify `vector` with graph cycle counts.
-/
namespace NCV.Witnesses
open TreeSeparation
variable {n : ℕ}

def triangle (S : Signing n) (x y z : Fin n) : ℕ :=
  if x = y ∨ y = z ∨ z = x then 0 else ((S x y ^^ S y z) ^^ S z x).toNat

/-- Twice the negative-triangle count through x (both orders of the other vertices). -/
def twice (S : Signing n) (x : Fin n) : ℕ := ∑ y, ∑ z, triangle S x y z

def statistic (S : Signing n) (t : ℕ) : ℕ := ∑ x, if twice S x = 2*t then 1 else 0

theorem triple {S T : Signing n} {π : Equiv.Perm (Fin n)} {d : Fin n → Bool}
    (h : Switches S T π d) (x y z : Fin n) :
    triangle T (π x) (π y) (π z) = triangle S x y z := by
  simp only [triangle, π.injective.eq_iff]
  split
  · rfl
  · next hs =>
    have hxy : x ≠ y := fun e => hs (.inl e)
    have hyz : y ≠ z := fun e => hs (.inr (.inl e))
    have hzx : z ≠ x := fun e => hs (.inr (.inr e))
    rw [h x y hxy, h y z hyz, h z x hzx]
    have cancel : ∀ a b c i j k : Bool,
        (((a ^^ (i ^^ j)) ^^ (b ^^ (j ^^ k))) ^^ (c ^^ (k ^^ i))) = ((a ^^ b) ^^ c) := by decide
    rw [cancel]

theorem invariant {S T : Signing n} {π : Equiv.Perm (Fin n)} {d : Fin n → Bool}
    (h : Switches S T π d) (t : ℕ) : statistic S t = statistic T t := by
  have hx (x : Fin n) : twice S x = twice T (π x) := by
    unfold twice
    apply Fintype.sum_equiv π
    intro y
    apply Fintype.sum_equiv π
    intro z
    exact (triple h x y z).symm
  unfold statistic
  apply Fintype.sum_equiv π
  intro x
  rw [hx]

def Separate (n : ℕ) (g h : Certificates.Graph) : Prop :=
  ¬ ∃ (π : Equiv.Perm (Fin n)) (d : Fin n → Bool), Switches (edge g) (edge h) π d

lemma via_statistic {g h : Certificates.Graph} (t : ℕ)
    (test : statistic (edge (n := n) g) t ≠ statistic (edge (n := n) h) t) : Separate n g h := by
  rintro ⟨π, d, hc⟩
  exact test (invariant hc t)

set_option maxHeartbeats 4000000
set_option maxRecDepth 4096
open Certificates in
theorem small : Separate 8 a8 b8 ∧ Separate 9 a9 b9 ∧ Separate 10 a10 b10 ∧ Separate 11 a11 b11 := by
  refine ⟨via_statistic 7 ?_, via_statistic 10 ?_, via_statistic 8 ?_, via_statistic 10 ?_⟩ <;> decide +kernel

open Certificates in
def pair (n : ℕ) : Certificates.Graph × Certificates.Graph :=
  if n = 8 then (a8, b8) else if n = 9 then (a9, b9) else
  if n = 10 then (a10, b10) else if n = 11 then (a11, b11) else
  (Certificates.treeA, Certificates.treeB)

open Certificates in
theorem chosen (n : ℕ) (hn : 8 ≤ n) :
    simple n (pair n).1 ∧ simple n (pair n).2 ∧
    vector n (pair n).1 = vector n (pair n).2 ∧ Separate n (pair n).1 (pair n).2 := by
  obtain ⟨ha,hb,hc,hd,he,hf,hg,hh,hi,hj⟩ := simplePairs
  obtain ⟨s8,s9,s10,s11⟩ := small
  by_cases hn8 : n = 8
  · subst n; exact ⟨ha, hb, vector8.1.trans vector8.2.symm, s8⟩
  by_cases hn9 : n = 9
  · subst n; exact ⟨hc, hd, vector9.1.trans vector9.2.symm, s9⟩
  by_cases hn10 : n = 10
  · subst n; exact ⟨he, hf, vector10.1.trans vector10.2.symm, s10⟩
  by_cases hn11 : n = 11
  · subst n; exact ⟨hg, hh, vector11.1.trans vector11.2.symm, s11⟩
  have hn12 : 12 ≤ n := by omega
  have mono {g : Certificates.Graph} (h : simple 12 g) : simple n g := by
    refine ⟨h.1, List.all_eq_true.mpr ?_⟩
    intro e he'
    have hb' := List.all_eq_true.mp h.2 e he'
    simp at hb' ⊢
    exact ⟨hb'.1, Nat.lt_of_lt_of_le hb'.2 hn12⟩
  rw [show pair n = (Certificates.treeA, Certificates.treeB) by simp [pair, hn8, hn9, hn10, hn11]]
  refine ⟨mono hi, mono hj, ?_, not_switching_equivalent hn12⟩
  unfold vector
  rw [funext (treeExpansion n)]

open Certificates in
theorem all_orders (n : ℕ) (hn : 8 ≤ n) :
    ∃ g h : Certificates.Graph, simple n g ∧ simple n h ∧ vector n g = vector n h ∧ Separate n g h :=
  ⟨(pair n).1, (pair n).2, chosen n hn⟩
end NCV.Witnesses
