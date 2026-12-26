import NCV.BarrierXIII
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Choose

/-! # Adaptive paths for a positive definite matrix gap

The local transition is supplied as a hypothesis. The state records the gap
and both invariants, so the chosen transition is valid on the entire path tree.
-/

namespace NCV.PathsXIV
open Matrix Finset NCV.BarrierXIII
open scoped ComplexOrder

variable {d n : ℕ}

private theorem scale_pos {G : Matrix (Fin d) (Fin d) ℂ} {r : ℝ}
    (hr : 0 < r) (h : G.PosDef) : (r • G).PosDef := by
  refine ⟨?_, fun x hx => ?_⟩
  · rw [IsHermitian, conjTranspose_smul, star_trivial, h.1]
  · rw [smul_mulVec_assoc, dotProduct_smul, Complex.real_smul]
    exact mul_pos (Complex.zero_lt_real.mpr hr) (h.2 _ hx)

private theorem initial [NeZero d] {φ : ℝ} (hφ : 0 < φ) :
    (trace (((d : ℝ) / φ) • (1 : Matrix (Fin d) (Fin d) ℂ))⁻¹).re = φ := by
  have hd : (0 : ℝ) < d := Nat.cast_pos.mpr (NeZero.pos d)
  have hu := div_pos hd hφ
  have hinv : (((d : ℝ) / φ) • (1 : Matrix (Fin d) (Fin d) ℂ))⁻¹ =
      ((d : ℝ) / φ)⁻¹ • (1 : Matrix (Fin d) (Fin d) ℂ) := by
    apply Matrix.inv_eq_right_inv
    rw [smul_mul_assoc, one_mul, smul_inv_smul₀ hu.ne']
  rw [hinv, trace_smul, trace_one, Fintype.card_fin, Complex.smul_re,
    Complex.natCast_re, smul_eq_mul, inv_div, div_mul_cancel₀ _ hd.ne']

variable {X : Type*} (next : X → Fin n → X) (t : X → Fin n → ℝ)

private theorem path_weights (ht : ∀ x i, 0 < t x i)
    (x : X) (m : ℕ) (z : Fin m → Fin n) (i : Fin n) :
    let w := pathValue next t (fun j => if j = i then 1 else 0) x m z
    0 ≤ w ∧ (i ∉ Set.range z → w = 0) := by
  induction m generalizing x with
  | zero => simp [pathValue]
  | succ m ih =>
    obtain ⟨hn, he⟩ := ih (next x (z 0)) (Fin.tail z)
    simp only [pathValue]
    refine ⟨add_nonneg (mul_nonneg (ht _ _).le (by split <;> simp)) hn, fun h => ?_⟩
    have h0 : z 0 ≠ i := fun e => h ⟨0, e⟩
    have htail : i ∉ Set.range (Fin.tail z) := by
      rintro ⟨j, hj⟩
      exact h ⟨j.succ, hj⟩
    rw [if_neg h0, mul_zero, zero_add, he htail]

private theorem path_gap (A : Fin n → Matrix (Fin d) (Fin d) ℂ)
    (G : X → Matrix (Fin d) (Fin d) ℂ) (hg : ∀ x, (G x).PosDef)
    (hs : ∀ x i, G (next x i) = G x + 1 - t x i • A i)
    (x : X) (m : ℕ) (z : Fin m → Fin n) :
    (G x + (m : ℝ) • (1 : Matrix (Fin d) (Fin d) ℂ) -
      ∑ i, pathValue next t (fun j => if j = i then 1 else 0) x m z • A i).PosDef := by
  induction m generalizing x with
  | zero => simpa [pathValue] using hg x
  | succ m ih =>
    have h := ih (next x (z 0)) (Fin.tail z)
    rw [hs] at h
    simp only [pathValue, add_smul, sum_add_distrib, mul_ite, mul_one, mul_zero,
      ite_smul, zero_smul, sum_ite_eq, mem_univ, if_true, Nat.cast_succ, one_smul]
    convert h using 1
    abel

/-- A transition with constant probability times weight yields a finite law
supported on at most `m` labels per path, with a strictly positive residual
and the same mean normalized weight for each label. -/
theorem iterate {d n : ℕ} [NeZero d] [NeZero n]
    (A : Fin n → Matrix (Fin d) (Fin d) ℂ) (φ : ℝ) (hφ : 0 < φ)
    (step : ∀ G : Matrix (Fin d) (Fin d) ℂ, G.PosDef → (trace G⁻¹).re ≤ φ →
      ∃ p t : Fin n → ℝ, (∑ i, p i) = 1 ∧ ∀ i,
        0 < p i ∧ 0 < t i ∧ p i * t i = 1 / (φ + 1) ∧
        (G + 1 - t i • A i).PosDef ∧ (trace (G + 1 - t i • A i)⁻¹).re ≤ φ)
    (m : ℕ) : ∃ (p : (Fin m → Fin n) → ℝ) (w : (Fin m → Fin n) → Fin n → ℝ),
      (∀ z, 0 < p z) ∧ (∑ z, p z) = 1 ∧ (∀ z i, 0 ≤ w z i) ∧
      (∀ z i, i ∉ Set.range z → w z i = 0) ∧ (∀ z, (1 - ∑ i, w z i • A i).PosDef) ∧
      ∀ i, ∑ z, p z * w z i = (m : ℝ) / (((d : ℝ) / φ + m) * (φ + 1)) := by
  let State := {G : Matrix (Fin d) (Fin d) ℂ // G.PosDef ∧ (trace G⁻¹).re ≤ φ}
  have hd : (0 : ℝ) < d := Nat.cast_pos.mpr (NeZero.pos d)
  let start : State := ⟨((d : ℝ) / φ) • 1, scale_pos (div_pos hd hφ) PosDef.one,
    (initial hφ).le⟩
  choose p t hp hs using fun x : State => step x.val x.property.1 x.property.2
  let go (x : State) (i : Fin n) : State :=
    ⟨x.val + 1 - t x i • A i, (hs x i).2.2.2⟩
  let u := (d : ℝ) / φ + m
  have hu : 0 < u := add_pos_of_pos_of_nonneg (div_pos hd hφ) (Nat.cast_nonneg _)
  have hw := path_weights go t (fun x i => (hs x i).2.1) start m
  refine ⟨pathMass go p start m,
    fun z i => u⁻¹ * pathValue go t (fun j => if j = i then 1 else 0) start m z,
    pathMass_pos go p (fun x i => (hs x i).1) start m, pathMass_sum go p hp start m,
    fun z i => mul_nonneg (inv_pos.mpr hu).le (hw z i).1, ?_, ?_, ?_⟩
  · intro z i hi
    simp only [(hw z i).2 hi, mul_zero]
  · intro z
    have h := path_gap go t A (fun x => x.val) (fun x => x.property.1)
      (fun _ _ => rfl) start m z
    change (((d : ℝ) / φ) • 1 + (m : ℝ) • (1 : Matrix (Fin d) (Fin d) ℂ) - _).PosDef at h
    rw [← add_smul] at h
    have h' := scale_pos (inv_pos.mpr hu) h
    rw [smul_sub, inv_smul_smul₀ hu.ne', smul_sum] at h'
    simpa only [MulAction.mul_smul] using h'
  · intro i
    simp_rw [mul_left_comm _ u⁻¹, ← mul_sum]
    rw [path_average go p t (B := φ + 1) hp (fun x j => (hs x j).2.2.1)]
    simp [u, div_eq_mul_inv]
    ring

end NCV.PathsXIV
