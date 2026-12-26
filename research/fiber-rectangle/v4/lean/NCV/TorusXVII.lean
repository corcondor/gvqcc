import Mathlib.Data.Matrix.Rank
import Mathlib.LinearAlgebra.Matrix.Permutation
import Mathlib.Logic.Equiv.Fin.Rotate
import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.GeomSum
import Mathlib.Tactic.Ring

/-!
# Algebraic rectangle identities and finite-dimensional shifts

The addition formula is used only through its separated difference kernel.
The trace and determinant obstructions distinguish additive and multiplicative
commutators; cyclic shifts and diagonal clocks realize every allowed phase.
-/

noncomputable section
namespace NCV.TorusXVII
open Matrix Finset

section Kernel
variable {X Y : Type*}

/-- The separated kernel after removal of row and column factors. -/
def K (a : X → ℂ) (b : Y → ℂ) : Matrix X Y ℂ := of fun x y => b y - a x

/-- Every two-by-two minor splits into a row difference and a column difference. -/
theorem det_rectangle (a : X → ℂ) (b : Y → ℂ) (x x' : X) (y y' : Y) :
    ((K a b).submatrix ![x, x'] ![y, y']).det = (a x - a x') * (b y - b y') := by
  simp [det_fin_two, K]
  ring

/-- The kernel factors through a space of dimension two. -/
theorem rank_le_two [Fintype Y] (a : X → ℂ) (b : Y → ℂ) : (K a b).rank ≤ 2 := by
  let L : Matrix X (Fin 2) ℂ := of fun x => ![1, -a x]
  let R : Matrix (Fin 2) Y ℂ := of fun i y => ![b y, 1] i
  have factor : K a b = L * R := by
    ext x y
    simp [K, L, R, Matrix.mul_apply, Fin.sum_univ_two, sub_eq_add_neg]
  rw [factor]
  exact (rank_mul_le_left L R).trans (L.rank_le_card_width.trans_eq (Fintype.card_fin 2))

/-- Three rows and columns always give a vanishing minor, even with repetitions. -/
theorem det_three (a : X → ℂ) (b : Y → ℂ) (x : Fin 3 → X) (y : Fin 3 → Y) :
    ((K a b).submatrix x y).det = 0 := by
  simp only [det_fin_three, submatrix_apply, K, of_apply]
  ring
end Kernel

section Commutators
variable {ι : Type*} [Fintype ι] (A B : Matrix ι ι ℂ)

/-- Cyclicity rules out nonzero trace for additive commutators. -/
theorem trace_commutator : (A * B - B * A).trace = 0 := by
  rw [trace_sub, trace_mul_comm, sub_self]

variable [DecidableEq ι]

/-- In positive finite dimension a scalar additive commutator vanishes. -/
theorem scalar_commutator_zero (hd : 0 < Fintype.card ι) {c : ℂ}
    (h : A * B - B * A = c • (1 : Matrix ι ι ℂ)) : c = 0 := by
  have ht := trace_commutator A B
  rw [h, trace_smul, trace_one, smul_eq_mul] at ht
  exact (mul_eq_zero.mp ht).resolve_right (Nat.cast_ne_zero.mpr hd.ne')

/-- Invertible projectively commuting matrices force a root of unity. -/
theorem phase_pow_card (hA : IsUnit A) (hB : IsUnit B) {ζ : ℂ}
    (h : A * B = ζ • (B * A)) : ζ ^ Fintype.card ι = 1 := by
  have ht := congrArg Matrix.det h
  rw [det_mul, det_smul, det_mul, mul_comm A.det] at ht
  have hn := mul_ne_zero ((isUnit_iff_isUnit_det B).mp hB).ne_zero
    ((isUnit_iff_isUnit_det A).mp hA).ne_zero
  exact mul_right_cancel₀ hn (ht.symm.trans (one_mul _).symm)
end Commutators

/-- The cyclic row shift and clock give the converse, including nonprimitive phases. -/
theorem exists_phase_iff (d : ℕ) (ζ : ℂ) :
    (∃ A B : Matrix (Fin d) (Fin d) ℂ, IsUnit A ∧ IsUnit B ∧ A * B = ζ • (B * A)) ↔
      ζ ^ d = 1 := by
  constructor
  · rintro ⟨A, B, hA, hB, h⟩
    simpa using phase_pow_card A B hA hB h
  intro hz
  refine ⟨(finRotate d).permMatrix ℂ, diagonal (fun i : Fin d => ζ ^ i.val), ?_, ?_, ?_⟩
  · rw [isUnit_iff_isUnit_det, det_permutation]
    exact IsUnit.map (Int.castRingHom ℂ) (Equiv.Perm.sign (finRotate d)).isUnit
  · rw [isUnit_iff_isUnit_det, det_diagonal, isUnit_iff_ne_zero]
    refine prod_ne_zero_iff.mpr fun i _ => pow_ne_zero _ ?_
    intro h
    rw [h, zero_pow (Nat.ne_of_gt (Nat.zero_le i.val |>.trans_lt i.isLt))] at hz
    exact zero_ne_one hz
  · ext i j
    rw [mul_diagonal, Matrix.smul_apply, diagonal_mul, smul_eq_mul]
    simp only [Equiv.Perm.permMatrix, PEquiv.toMatrix_apply, Equiv.toPEquiv_apply,
      Option.mem_def, Option.some.injEq]
    split
    · rename_i he
      subst j
      rw [one_mul, mul_one]
      cases d with
      | zero => exact Fin.elim0 i
      | succ n =>
        rw [coe_finRotate]
        split
        · rename_i hi
          subst i
          rw [Fin.val_last, pow_zero, ← pow_succ', hz]
        · exact pow_succ' _ _
    · simp

section Differences
variable {R : Type*} [Ring R]

/-- The ordered mixed difference is an exact product, even without commutation. -/
theorem mixed_factor (M N : R) : M * N - M - N + 1 = (M - 1) * (N - 1) := by
  rw [sub_mul, one_mul, mul_sub, mul_one, sub_sub_eq_add_sub]
  abel

/-- Sum translated unit rectangles into one large rectangle. -/
theorem mixed_telescope (M N : R) (m n : ℕ) :
    (∑ i ∈ range m, M ^ i) * (M * N - M - N + 1) * (∑ j ∈ range n, N ^ j) =
      M ^ m * N ^ n - M ^ m - N ^ n + 1 := by
  rw [mixed_factor, mixed_factor, ← _root_.mul_assoc, geom_sum_mul,
    _root_.mul_assoc, mul_geom_sum]

/-- For commuting shifts the same sum can act entirely from the left. -/
theorem mixed_commuting {M N : R} (h : Commute M N) (m n : ℕ) :
    (∑ i ∈ range m, M ^ i) * (∑ j ∈ range n, N ^ j) * (M * N - M - N + 1) =
      M ^ m * N ^ n - M ^ m - N ^ n + 1 := by
  have hc : Commute (M * N - M - N + 1) N :=
    (((h.mul_left (Commute.refl N)).sub_left h).sub_left (Commute.refl N)).add_left
      (Commute.one_left N)
  rw [← mixed_telescope, _root_.mul_assoc, _root_.mul_assoc,
    (Commute.sum_right (range n) (fun j => N ^ j) _ (fun j _ => hc.pow_right j)).eq]
end Differences
end NCV.TorusXVII
