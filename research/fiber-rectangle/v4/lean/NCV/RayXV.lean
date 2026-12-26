import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FinCases

/-!
# A tight frame of nine qutrit rays

Each block of three rays occupies a different coordinate plane. Within a block,
the first nonzero amplitude in cyclic order is fixed, and the other rotates by
a cube root of unity. Thus off-diagonal cancellation determines the ratios of
the weights in each block; the diagonal equations then fix the three scales.
-/

namespace NCV.RayXV
open Matrix
open scoped ComplexOrder Matrix

noncomputable def ray (z : ℂ) (i : Fin 9) (j : Fin 3) : ℂ :=
  if j.val = (i.val/3+1)%3 then 7 else if j.val = (i.val/3+2)%3 then -(6+2*z)*z^(i.val%3) else 0

theorem exists_z : ∃ z : ℂ, z^2 + z + 1 = 0 ∧ star z = z^2 := by
  refine ⟨⟨-1/2, Real.sqrt 3 / 2⟩, ?_, ?_⟩
  all_goals
    apply Complex.ext <;> simp [pow_two, Complex.star_def] <;>
      nlinarith [Real.sq_sqrt (by norm_num : (3:ℝ) ≥ 0)]

private noncomputable def c (z : ℂ) (k : ℕ) := -(6+2*z)*z^k

variable {z : ℂ}

private theorem c_norm (hz : z^2+z+1=0) (hs : star z=z^2) (k : ℕ) :
    c z k * (starRingEnd ℂ) (c z k) = 28 := by
  change c z k * star (c z k) = 28
  have hunit : z * star z = 1 := by rw [hs]; linear_combination (z-1)*hz
  have h : (6+2*z) * star (6+2*z) = 28 := by
    rw [star_add, StarMul.star_mul, star_ofNat, star_ofNat, hs]
    linear_combination (4*z+8)*hz
  unfold c
  rw [StarMul.star_mul, star_pow, star_neg]
  calc
    _ = ((6+2*z)*star (6+2*z))*(z*star z)^k := by rw [mul_pow]; ring
    _ = 28 := by rw [h, hunit, one_pow, mul_one]

private theorem c_sum (hz : z^2+z+1=0) : c z 0 + c z 1 + c z 2 = 0 := by
  unfold c
  linear_combination -(6+2*z)*hz

private theorem ray_c (z : ℂ) (i : Fin 9) (j : Fin 3) :
    ray z i j = if j.val = (i.val/3+1)%3 then 7 else
      if j.val = (i.val/3+2)%3 then c z (i.val%3) else 0 := rfl

set_option maxHeartbeats 1000000 in
theorem ray_trace (hz : z^2+z+1=0) (hs : star z=z^2) :
    ∀ i, (trace (vecMulVec (ray z i) (star (ray z i)))).re = 77 := by
  intro i
  fin_cases i <;> norm_num [trace, Fin.sum_univ_succ, vecMulVec_apply, Pi.star_apply,
    Fin.coe_ofNat_eq_mod, ray_c, c_norm hz hs]

private theorem sum_nine {M : Type} [AddCommMonoid M] (f : Fin 9 → M) :
    ∑ i, f i = f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6 + f 7 + f 8 := by
  simp only [Fin.sum_univ_succ, Finset.univ_eq_empty, Finset.sum_empty, add_zero, add_assoc]
  rfl

set_option maxHeartbeats 1000000 in
theorem ray_total (hz : z^2+z+1=0) (hs : star z=z^2) :
    (∑ i, vecMulVec (ray z i) (star (ray z i))) = (231:ℝ) • (1 : Matrix (Fin 3) (Fin 3) ℂ) := by
  have hc := c_sum hz
  have hc' := congrArg (starRingEnd ℂ) hc
  rw [map_add, map_add, map_zero] at hc'
  apply Matrix.ext
  intro i j
  rw [Matrix.sum_apply, sum_nine]
  fin_cases i <;> fin_cases j <;>
    norm_num [vecMulVec_apply, Pi.star_apply,
      Fin.coe_ofNat_eq_mod, ray_c, c_norm hz hs, Matrix.one_apply, Complex.real_smul]
  all_goals first | linear_combination 7 * hc | linear_combination 7 * hc'

theorem ray_ne (hz : z^2+z+1=0) (hs : star z=z^2) : ∀ i, ray z i ≠ 0 := by
  intro i h
  have h' := ray_trace hz hs i
  rw [h] at h'
  norm_num [trace, vecMulVec_apply] at h'

/-- A cyclic off-diagonal entry vanishes only when the three real
weights in that block are equal. -/
private theorem triple (hz : z^2+z+1=0) (hs : star z=z^2) (x y t : ℝ)
    (h : (x:ℂ) * (c z 0 * 7) + y * (c z 1 * 7) + t * (c z 2 * 7) = 0) :
    y = x ∧ t = x := by
  have hc : c z 0 * 7 ≠ 0 := by
    refine mul_ne_zero ?_ (by norm_num)
    intro e
    have hh := c_norm hz hs 0
    rw [e] at hh
    norm_num at hh
  have he : (x:ℂ) + y*z + t*z^2 = 0 := by
    apply (mul_eq_zero.mp (show c z 0 * 7 * ((x:ℂ) + y*z + t*z^2) = 0 from ?_)).resolve_left hc
    unfold c at *
    linear_combination h
  have hc' := congrArg star he
  have hs' : star (z^2) = z := by rw [← hs, star_star]
  simp only [star_add, StarMul.star_mul, hs, hs', star_zero,
    show ∀ r : ℝ, star (r:ℂ) = r from Complex.conj_ofReal] at hc'
  have hn : z-z^2 ≠ 0 := by
    have e : (z-z^2)^2 = -3 := by linear_combination (z^2-3*z+3)*hz
    intro heq
    rw [heq] at e
    norm_num at e
  have hy : (y:ℂ) = t := by
    apply sub_eq_zero.mp
    apply (mul_eq_zero.mp (show (z-z^2) * ((y:ℂ)-t) = 0 from ?_)).resolve_left hn
    linear_combination he - hc'
  have ht : (t:ℂ) = x := by
    rw [hy] at he
    linear_combination (t:ℂ)*hz - he
  exact ⟨Complex.ofReal_injective (hy.trans ht), Complex.ofReal_injective ht⟩

/- In fact the only real scaling of the nine outer products that gives
identity has all nine weights equal to `1 / 231`. -/
set_option maxHeartbeats 1600000 in
theorem weights_ne (hz : z^2+z+1=0) (hs : star z=z^2) (w : Fin 9 → ℝ)
    (hw : (∑ i, w i • vecMulVec (ray z i) (star (ray z i))) = 1) : ∀ i, w i ≠ 0 := by
  have entry (a b : Fin 3) := congrArg (fun A : Matrix (Fin 3) (Fin 3) ℂ => A a b) hw
  simp only [Matrix.sum_apply, sum_nine, Matrix.smul_apply, Complex.real_smul,
    vecMulVec_apply, Pi.star_apply, Matrix.one_apply] at entry
  have e0 := entry 2 1
  have e1 := entry 0 2
  have e2 := entry 1 0
  have d0 := entry 0 0
  have d1 := entry 1 1
  have d2 := entry 2 2
  norm_num [Fin.coe_ofNat_eq_mod, ray_c, c_norm hz hs]
    at e0 e1 e2 d0 d1 d2
  obtain ⟨h1,h2⟩ := triple hz hs (w 0) (w 1) (w 2) e0
  obtain ⟨h4,h5⟩ := triple hz hs (w 3) (w 4) (w 5) e1
  obtain ⟨h7,h8⟩ := triple hz hs (w 6) (w 7) (w 8) e2
  simp only [h1,h2,h4,h5,h7,h8] at d0 d1 d2
  -- The diagonal equations are cyclic shifts of 147 x + 84 z = 1.
  -- Eliminate two variables at a time, keeping integers: 8547 = 37 * 231.
  have a : 8547 * (w 0:ℂ) = 37 := by linear_combination 49*d1 + 16*d2 - 28*d0
  have b : 8547 * (w 3:ℂ) = 37 := by linear_combination 49*d2 + 16*d0 - 28*d1
  have f : 8547 * (w 6:ℂ) = 37 := by linear_combination 49*d0 + 16*d1 - 28*d2
  have ne (r : ℝ) (h : 8547 * (r:ℂ) = 37) : r ≠ 0 := by
    intro hr
    rw [hr] at h
    norm_num at h
  intro i
  fin_cases i
  · exact ne _ a
  · exact h1 ▸ ne _ a
  · exact h2 ▸ ne _ a
  · exact ne _ b
  · exact h4 ▸ ne _ b
  · exact h5 ▸ ne _ b
  · exact ne _ f
  · exact h7 ▸ ne _ f
  · exact h8 ▸ ne _ f

end NCV.RayXV
