import NCV.RayXV
import Mathlib.Tactic.LinearCombination
import Mathlib.Data.Finset.Powerset
import Mathlib.Data.List.Sublists
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FinCases

/-! # A finite dual net of qutrit witnesses
Eisenstein integers are pairs, with the second component the coefficient
of a primitive cubic root of unity. The witnesses are lists of columns,
so their quadratic forms are nonnegative by construction. -/
namespace NCV.CertificateXV
open NCV.RayXV Matrix Finset
set_option maxHeartbeats 5000000
set_option maxRecDepth 4000
abbrev E := ℤ × ℤ
abbrev C := Fin 3 → Fin 3 → E
abbrev Entry := Finset (Fin 9) × C

def mul (x y : E) : E := (x.1*y.1-x.2*y.2, x.1*y.2+x.2*y.1-x.2*y.2)
def bar (x : E) : E := (x.1-x.2,-x.2)
def sq (x : E) : ℤ := x.1*x.1-x.1*x.2+x.2*x.2
def root (i : ℕ) : E := if i%3 = 0 then (1,0) else if i%3 = 1 then (0,1) else (-1,-1)
def vec (i : Fin 9) (j : Fin 3) : E :=
  if j.val = (i.val/3+1)%3 then (7,0) else if j.val = (i.val/3+2)%3 then
    mul (-6,-2) (root i.val) else 0

-- A, B in the paper are simultaneous shifts in row and phase.
def perm (t i : Fin 9) : Fin 9 :=
  ⟨3*((i.val/3+t.val/3)%3)+(i.val+t.val)%3, by omega⟩

def transport (t : Fin 9) (c : C) : C := fun b j =>
  mul (root (t.val*((j.val+3-t.val/3)%3))) (c b ⟨(j.val+3-t.val/3)%3, by omega⟩)

def reps : List Entry := [
  ({0, 1, 2, 3, 4}, ![![(-1,0), (0,0), (-3,-8)],
      ![(0,0), (3,-3), (0,0)],
      ![(-1,0), (0,0), (0,0)]]),
  ({0, 1, 2, 3, 6}, ![![(-55,0), (115,43), (28,-17)],
      ![(-26,0), (-54,-20), (60,-36)],
      ![(4,0), (2,1), (1,-1)]]),
  ({0, 1, 2, 3, 7}, ![![(-71,0), (-56,93), (36,-22)],
      ![(33,0), (-26,43), (-78,47)],
      ![(5,0), (-1,1), (2,-1)]]),
  ({0, 1, 2, 3, 8}, ![![(-69,0), (-91,-145), (35,-21)],
      ![(33,0), (-42,-67), (-76,45)],
      ![(5,0), (-1,-2), (2,-1)]]),
  ({0, 1, 2, 6, 7}, ![![(1,0), (-1,-2), (0,0)],
      ![(0,0), (0,0), (0,0)],
      ![(0,0), (0,0), (0,0)]]),
  ({0, 1, 3, 4, 6}, ![![(-3,0), (4,2), (-2,-5)],
      ![(1,0), (1,0), (0,0)],
      ![(0,0), (0,0), (0,0)]]),
  ({0, 1, 3, 4, 7}, ![![(25,0), (-24,-34), (-10,32)],
      ![(24,0), (23,0), (23,5)],
      ![(0,0), (0,0), (0,0)]]),
  ({0, 1, 3, 4, 8}, ![![(-52,0), (30,-43), (-75,-86)],
      ![(-53,0), (-55,-37), (49,10)],
      ![(1,0), (-1,-1), (0,-1)]]),
  ({0, 1, 3, 5, 6}, ![![(54,0), (-44,-75), (-88,-11)],
      ![(-54,0), (37,-19), (-10,40)],
      ![(1,0), (1,0), (1,1)]]),
  ({0, 1, 3, 5, 7}, ![![(-2,0), (-1,2), (3,2)],
      ![(0,0), (0,0), (0,0)],
      ![(0,0), (0,0), (0,0)]]),
  ({0, 1, 3, 5, 8}, ![![(-42,0), (-57,-17), (52,68)],
      ![(39,0), (0,36), (-6,32)],
      ![(2,0), (-2,-2), (2,0)]]),
  ({0, 1, 3, 6, 8}, ![![(-47,0), (47,-20), (-18,-44)],
      ![(-36,0), (-38,-19), (44,15)],
      ![(1,0), (0,-1), (1,0)]]),
  ({0, 1, 4, 5, 6}, ![![(-25,0), (9,-24), (-40,-9)],
      ![(-23,0), (21,22), (18,22)],
      ![(2,0), (2,1), (0,1)]]),
  ({0, 1, 4, 5, 8}, ![![(-2,0), (-2,-3), (-2,1)],
      ![(0,0), (0,0), (0,0)],
      ![(0,0), (0,0), (0,0)]])]

def key (s : List (Fin 9)) := (s.map fun i => 2^i.val).sum

-- Seven bits per mask. Select a representative and a translation. This
-- index is only a hint: every inequality is checked on the actual five-set.
def lookup (s : List (Fin 9)) : C :=
  let n := (0x2b0000000000002c000001100650800000000000002a00000230040c00000001a0088780001c4000c0000000000000000004000003a00c6180000004d017eb0000f7280b000000000007801ab78000d39809e00000011be00c2000004a00000000000000000000000005000006b01c3c8000000320111d800141a80e800000000005d0152580018a380fa000000165f00c6000004c000000000000000000e0080b8000de500ea0000001a1780b40000016000000000000014b7007e000002600000000000036000000000000000000000000000000000000000300000550132f00000007101eb48001ef0008a00000000004200e58000192b80780000001ca70066000004800000000000000000160034f8000bae00ce0000001b6080a2000003a0000000000000127b806c00000140000000000002400000000000000000000000000000001e00546000102980d80000001d9c00900000028000000000000016f3005a0000038000000000000120000000000000000000000000000a14804e0000002000000000000040000000000000000000000000000000000000000000000000000000000000000000000000000000000 >>> (7*key s))%128
  transport ⟨n%9, by omega⟩ (reps[n/9]?.getD (∅,0)).2

def mass (c : C) : ℤ := ∑ b, ∑ j, sq (c b j)

def score (c : C) (i : Fin 9) : ℤ := ∑ b, sq (∑ j, mul (bar (c b j)) (vec i j))

def Check (s : List (Fin 9)) : Prop :=
  0 < mass (lookup s) ∧ ∀ i ∈ s, 308*mass (lookup s) ≤ 9*score (lookup s) i
instance (s : List (Fin 9)) : Decidable (Check s) := by unfold Check; infer_instance

theorem valid : ∀ s ∈ (List.finRange 9).sublistsLen 5, Check s := by decide +kernel

theorem coverage (s : Finset (Fin 9)) (h : s ∈ (Finset.univ : Finset (Fin 9)).powersetCard 5) :
    ∃ c : C, 0 < mass c ∧ ∀ i ∈ s, 308*mass c ≤ 9*score c i := by
  let a := (List.finRange 9).filter (fun i => i ∈ s)
  have he : ∀ i, i ∈ a ↔ i ∈ s := by simp [a, List.mem_finRange]
  have hm : a.toFinset = s := by ext i; simp [he]
  have hn : a.Nodup := (List.nodup_finRange 9).filter _
  have hl : a.length = 5 := by
    rw [← List.toFinset_card_of_nodup hn, hm, (Finset.mem_powersetCard.mp h).2]
  have ht := valid a (List.mem_sublistsLen.mpr ⟨List.filter_sublist, hl⟩)
  exact ⟨lookup a,ht.1,fun i hi => ht.2 i ((he i).mpr hi)⟩

noncomputable def ev (z : ℂ) (x : E) := (x.1 : ℂ) + x.2*z
variable {z : ℂ}

theorem ev_mul (hz : z^2+z+1=0) (x y : E) : ev z (mul x y) = ev z x * ev z y := by
  simp only [ev, mul, Int.cast_sub, Int.cast_add, Int.cast_mul]
  linear_combination - (x.2 : ℂ) * y.2 * hz

theorem ev_bar (hz : z^2+z+1=0) (hs : star z=z^2) (x : E) : ev z (bar x) = star (ev z x) := by
  simp only [ev, bar, Int.cast_sub, Int.cast_neg, star_add, StarMul.star_mul, star_intCast, hs]
  linear_combination - (x.2 : ℂ) * hz

theorem ev_norm (hz : z^2+z+1=0) (hs : star z=z^2) (x : E) :
    Complex.normSq (ev z x) = (sq x : ℝ) := by
  apply Complex.ofReal_injective
  rw [← Complex.mul_conj, ← Complex.star_def, ← ev_bar hz hs, ← ev_mul hz]
  simp only [ev, mul, bar, sq]
  push_cast
  ring

theorem ev_sum (z : ℂ) (x : Fin 3 → E) : ev z (∑ j, x j) = ∑ j, ev z (x j) := by
  simp [Fin.sum_univ_succ, ev];ring

theorem ev_vec (z : ℂ) (i : Fin 9) (j : Fin 3) (hz : z^2+z+1=0) : ev z (vec i j) = ray z i j := by
  have hr : ev z (root i.val) = z^(i.val%3) := by
    rcases (show i.val % 3 = 0 ∨ i.val % 3 = 1 ∨ i.val % 3 = 2 by omega) with hi | hi | hi
    · simp [root,hi,ev]
    · simp [root,hi,ev]
    · norm_num [root,hi,ev]; linear_combination -hz
  unfold vec ray
  split
  · norm_num [ev]
  · split
    · rw [ev_mul hz, hr];apply congrArg (· * z ^ (i.val % 3));norm_num [ev];ring
    · simp [ev]

theorem complex_cover (hz : z^2+z+1=0) (hs : star z=z^2) :
    ∀ s ∈ (Finset.univ : Finset (Fin 9)).powersetCard 5,
    ∃ c : Fin 3 → Fin 3 → ℂ, (0 < ∑ b, ∑ j, Complex.normSq (c b j)) ∧
      ∀ i ∈ s, 308 * (∑ b, ∑ j, Complex.normSq (c b j)) ≤
                 9 * (∑ b, Complex.normSq (∑ j, star (c b j) * ray z i j)) := by
  intro s h
  obtain ⟨c,hgood⟩ := coverage s h
  refine ⟨fun b j => ev z (c b j),?_,fun i hi => ?_⟩
  · simp_rw [ev_norm hz hs]
    have hm : 0 < mass c := hgood.1
    unfold mass at hm
    exact_mod_cast hm
  · have H : 308 * mass c ≤ 9 * score c i := hgood.2 i hi
    unfold mass score at H
    have dot (b : Fin 3) : (∑ j, star (ev z (c b j)) * ray z i j) =
        ev z (∑ j, mul (bar (c b j)) (vec i j)) := by
      rw [ev_sum]
      simp_rw [ev_mul hz, ev_bar hz hs, ev_vec z _ _ hz]
    simp_rw [dot, ev_norm hz hs]
    exact_mod_cast H

end NCV.CertificateXV
