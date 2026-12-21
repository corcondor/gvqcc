import Mathlib.Data.Fin.Tuple.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Upper spectral barrier: finite scalar calculations (Part XIII)

The gaps are the distances from a barrier to the eigenvalues. The two trace
identities for the measurement and the formula for the rank-one inverse
update are inputs, not results about operators in this file.
-/

namespace NCV.BarrierXIII
open Finset
noncomputable section

variable {J I : Type*} [Fintype J] [Fintype I]

def potential (g : J → ℝ) : ℝ := ∑ j, 1 / g j

def shifted (g : J → ℝ) (δ : ℝ) : ℝ := ∑ j, 1 / (g j + δ)

def squareSum (g : J → ℝ) (δ : ℝ) : ℝ := ∑ j, 1 / (g j + δ) ^ 2

def potentialDrop (g : J → ℝ) (δ : ℝ) : ℝ := ∑ j, (1 / g j - 1 / (g j + δ))

theorem drop_eq (g : J → ℝ) (δ : ℝ) :
    potentialDrop g δ = potential g - shifted g δ := by
  rw [potentialDrop, sum_sub_distrib, potential, shifted]

variable {g : J → ℝ} {δ φ : ℝ}

theorem drop_pos [Nonempty J] (hg : ∀ j, 0 < g j) (hδ : 0 < δ) :
    0 < potentialDrop g δ := by
  exact sum_pos (fun j _ => sub_pos.mpr (one_div_lt_one_div_of_lt (hg j)
    (lt_add_of_pos_right _ hδ))) univ_nonempty

/-- The comparison follows termwise, before taking the ratio. -/
theorem square_ratio_le [Nonempty J] (hg : ∀ j, 0 < g j) (hδ : 0 < δ) :
    squareSum g δ / potentialDrop g δ ≤ 1 / δ := by
  rw [div_le_div_iff₀ (drop_pos hg hδ) hδ, one_mul, squareSum, sum_mul, potentialDrop]
  refine sum_le_sum fun j _ => ?_
  have hp := hg j
  have hq := add_pos hp hδ
  field_simp
  apply div_le_div_of_nonneg_left hδ.le (mul_pos hp hq)
  rw [sq]
  exact mul_le_mul_of_nonneg_right (le_add_of_nonneg_right hδ.le) hq.le

def score (b c Δ : ℝ) : ℝ := b + c / Δ

theorem score_total_le [Nonempty J] (hg : ∀ j, 0 < g j) (hδ : 0 < δ)
    (hφ : potential g ≤ φ) {b c : I → ℝ}
    (hb : ∑ i, b i = shifted g δ) (hc : ∑ i, c i = squareSum g δ) :
    (∑ i, score (b i) (c i) (potentialDrop g δ)) ≤ φ + 1 / δ := by
  simp only [score, sum_add_distrib, div_eq_mul_inv, ← sum_mul, hb, hc]
  simp only [← div_eq_mul_inv]
  have hd := drop_pos hg hδ
  rw [drop_eq] at hd
  exact add_le_add (by linarith) (square_ratio_le hg hδ)

def prob (S s : ℝ) : ℝ := s / S

def weight (B S s : ℝ) : ℝ := S / (B * s)

theorem step_bounds {b c Δ B S : ℝ} (hb : 0 < b) (hc : 0 < c) (hd : 0 < Δ)
    (hs : 0 < S) (hB : S ≤ B) :
    let s := score b c Δ
    let t := weight B S s
    0 < prob S s ∧ 0 < t ∧ prob S s * t = 1 / B ∧ b * t < 1 ∧
      t * c / (1 - t * b) ≤ Δ := by
  have hbp := hs.trans_le hB
  have hp : 0 < score b c Δ := add_pos hb (div_pos hc hd)
  let t := weight B S (score b c Δ)
  have ht : 0 < t := div_pos hs (mul_pos hbp hp)
  have hts : t * score b c Δ ≤ 1 := by
    rw [show t = S / (B * score b c Δ) from rfl, div_mul_eq_mul_div,
      div_le_iff₀ (mul_pos hbp hp), one_mul]
    exact mul_le_mul_of_nonneg_right hB hp.le
  have htb : t * b < 1 :=
    (mul_lt_mul_of_pos_left (lt_add_of_pos_right b (div_pos hc hd)) ht).trans_le hts
  refine ⟨div_pos hp hs, ht, ?_, (mul_comm b t).trans_lt htb, ?_⟩
  · dsimp [prob, weight]
    field_simp
    exact mul_comm _ _
  · apply (div_le_iff₀ (sub_pos.mpr htb)).mpr
    rw [score, mul_add, ← mul_div_assoc] at hts
    have h := (div_le_iff₀ hd).mp (le_sub_iff_add_le'.mpr hts)
    exact h.trans_eq (mul_comm _ _)

/-- All assertions for one node, including the potential after the scalar
increment given by the rank-one update. -/
theorem barrier_step [Nonempty J] [Nonempty I] (hg : ∀ j, 0 < g j) (hδ : 0 < δ)
    (hφ : potential g ≤ φ) {b c : I → ℝ} (hb : ∀ i, 0 < b i) (hc : ∀ i, 0 < c i)
    (hb' : ∑ i, b i = shifted g δ) (hc' : ∑ i, c i = squareSum g δ) :
    let Δ := potentialDrop g δ
    let B := φ + 1 / δ
    let s := fun i => score (b i) (c i) Δ
    let S := ∑ i, s i
    let p := fun i => prob S (s i)
    let t := fun i => weight B S (s i)
    0 < S ∧ S ≤ B ∧ (∑ i, p i) = 1 ∧ ∀ i,
      0 < p i ∧ 0 < t i ∧ p i * t i = 1 / B ∧ b i * t i < 1 ∧
      t i * c i / (1 - t i * b i) ≤ Δ ∧
      shifted g δ + t i * c i / (1 - t i * b i) ≤ potential g := by
  intro Δ B s S p t
  have hd : 0 < Δ := drop_pos hg hδ
  have hs : 0 < S := sum_pos (fun i _ => add_pos (hb i) (div_pos (hc i) hd)) univ_nonempty
  have hB : S ≤ B := score_total_le hg hδ hφ hb' hc'
  refine ⟨hs, hB, ?_, fun i => ?_⟩
  · simp only [p, prob, div_eq_mul_inv, ← sum_mul]
    exact mul_inv_cancel₀ hs.ne'
  · obtain ⟨hp, ht, he, hl, hu⟩ := step_bounds (hb i) (hc i) hd hs hB
    refine ⟨hp, ht, he, hl, hu, ?_⟩
    apply (add_le_add le_rfl hu).trans
    rw [show Δ = potential g - shifted g δ from drop_eq g δ]
    linarith

/-- The guaranteed factor after dividing total expected weight by the
terminal barrier. -/
def success (d φ m δ : ℝ) : ℝ := m / ((d / φ + m * δ) * (φ + 1 / δ))

theorem success_eq {d r : ℝ} (hd : 0 < d) (hr : 0 < r) :
    success d (1 / r) (r ^ 2 * d) 1 = r ^ 2 / (1 + r) ^ 2 := by
  unfold success
  field_simp
  ring

theorem success_sqrt {d k : ℝ} (hd : 0 < d) (hk : 1 < k) :
    success d (1 / Real.sqrt (k - 1)) ((k - 1) * d) 1 =
      (Real.sqrt (k - 1) / (1 + Real.sqrt (k - 1))) ^ 2 := by
  have he := success_eq hd (Real.sqrt_pos.2 (sub_pos.mpr hk))
  rw [Real.sq_sqrt (sub_nonneg.mpr hk.le)] at he
  rw [he, div_pow, Real.sq_sqrt (sub_nonneg.mpr hk.le)]

/-! ## Adaptive finite paths

The state may be the entire history. No independence between steps is assumed.
-/

variable {X : Type*} (next : X → I → X) (p t : X → I → ℝ)

/-- Path probability is the product of conditional probabilities. -/
def pathMass (x : X) : (n : ℕ) → (Fin n → I) → ℝ
  | 0, _ => 1
  | n + 1, w => p x (w 0) * pathMass (next x (w 0)) n (Fin.tail w)

/-- Weighted sum of an arbitrary real test function along one path. -/
def pathValue (f : I → ℝ) (x : X) : (n : ℕ) → (Fin n → I) → ℝ
  | 0, _ => 0
  | n + 1, w => t x (w 0) * f (w 0) + pathValue f (next x (w 0)) n (Fin.tail w)

private theorem sum_paths (n : ℕ) (F : (Fin (n + 1) → I) → ℝ) :
    ∑ w, F w = ∑ i : I, ∑ w : Fin n → I, F (Fin.cons i w) := by
  rw [← Equiv.sum_comp (Fin.consEquiv (fun _ : Fin (n+1) => I)) F, Fintype.sum_prod_type]
  rfl

omit [Fintype I] in
theorem pathMass_pos (hp : ∀ x i, 0 < p x i) (x : X) (n : ℕ) (w : Fin n → I) :
    0 < pathMass next p x n w := by
  induction n generalizing x with
  | zero => exact zero_lt_one
  | succ n ih => exact mul_pos (hp x (w 0)) (ih _ _)

theorem pathMass_sum (hp : ∀ x, ∑ i, p x i = 1) (x : X) (n : ℕ) :
    ∑ w, pathMass next p x n w = 1 := by
  induction n generalizing x with
  | zero => simp [pathMass]
  | succ n ih =>
    rw [sum_paths]
    simp only [pathMass, Fin.cons_zero, Fin.tail_cons, ← mul_sum, ih, mul_one, hp]

/-- The same coefficient is obtained for every outcome, even when all
conditional distributions are chosen adaptively. -/
theorem path_average {B : ℝ} (hp : ∀ x, ∑ i, p x i = 1)
    (ht : ∀ x i, p x i * t x i = 1 / B) (f : I → ℝ) (x : X) (n : ℕ) :
    ∑ w, pathMass next p x n w * pathValue next t f x n w = (n : ℝ) / B * ∑ i, f i := by
  induction n generalizing x with
  | zero => simp [pathValue]
  | succ n ih =>
    rw [sum_paths]
    have aux (i : I) :
        ∑ w : Fin n → I, pathMass next p x (n + 1) (Fin.cons i w) *
          pathValue next t f x (n + 1) (Fin.cons i w) =
          (1 / B) * f i + p x i * ((n : ℝ) / B * ∑ j, f j) := by
      simp only [pathMass, pathValue, Fin.cons_zero, Fin.tail_cons, mul_assoc, ← mul_sum]
      simp only [mul_add, sum_add_distrib, ← sum_mul, pathMass_sum next p hp, one_mul, ih]
      rw [← mul_assoc, ht]
    simp_rw [aux]
    rw [sum_add_distrib, ← mul_sum, ← sum_mul, hp, one_mul, Nat.cast_succ, add_div, add_mul]
    exact add_comm _ _

/-- After dividing by the terminal barrier the average weight of *each*
label equals the scalar success factor. -/
theorem outcome_average [DecidableEq I] (hp : ∀ x, ∑ i, p x i = 1)
    (ht : ∀ x i, p x i * t x i = 1 / (φ + 1 / δ))
    (x : X) (n : ℕ) (d : ℝ) (a : I) :
    (∑ w, pathMass next p x n w * pathValue next t (fun i => if i = a then 1 else 0) x n w) /
        (d / φ + n * δ) = success d φ n δ := by
  rw [path_average next p t hp ht]
  simp [success, div_eq_mul_inv]
  ring

/-- The initial barrier `d / φ` has potential `φ` when the starting
operator is zero and there are `d` eigenvalues. -/
theorem initial_potential (J : Type*) [Fintype J] [Nonempty J] (φ : ℝ) :
    potential (fun _ : J => (Fintype.card J : ℝ) / φ) = φ := by
  have hd : (Fintype.card J : ℝ) ≠ 0 := by positivity
  simp only [potential, sum_const, card_univ, nsmul_eq_mul, one_div, inv_div]
  field_simp

/-- Combine the local certificates with adaptive averaging at the optimized
parameters. `X` indexes admissible nodes (positive gaps, potential at most
`φ`); the choice of probabilities and weights works for *any* transition
among them. The local inequality is what certifies admissibility of the next
node when the rank-one update formula holds. -/
theorem adaptive_success [Nonempty J] [Nonempty I] [DecidableEq I]
    {k d : ℝ} {n : ℕ} (hk : 1 < k) (hd : 0 < d) (hn : (n : ℝ) = (k - 1) * d)
    {g : X → J → ℝ} {b c : X → I → ℝ}
    (hg : ∀ x j, 0 < g x j) (hφ : ∀ x, potential (g x) ≤ 1 / Real.sqrt (k - 1))
    (hb : ∀ x i, 0 < b x i) (hc : ∀ x i, 0 < c x i)
    (hb' : ∀ x, ∑ i, b x i = shifted (g x) 1) (hc' : ∀ x, ∑ i, c x i = squareSum (g x) 1) :
    ∃ p t : X → I → ℝ,
      (∀ x i, 0 < t x i ∧ b x i * t x i < 1 ∧
        shifted (g x) 1 + t x i * c x i / (1 - t x i * b x i) ≤ potential (g x)) ∧
      ∀ (next : X → I → X) (x : X),
        (∀ w, 0 < pathMass next p x n w) ∧ (∑ w, pathMass next p x n w) = 1 ∧
        ∀ a : I, (∑ w, pathMass next p x n w *
          pathValue next t (fun i => if i = a then 1 else 0) x n w) /
          (d / (1 / Real.sqrt (k - 1)) + n) =
          (Real.sqrt (k - 1) / (1 + Real.sqrt (k - 1))) ^ 2 := by
  let φ := 1 / Real.sqrt (k - 1)
  let s := fun x i => score (b x i) (c x i) (potentialDrop (g x) 1)
  let S := fun x => ∑ i, s x i
  let p := fun x i => prob (S x) (s x i)
  let t := fun x i => weight (φ + 1 / 1) (S x) (s x i)
  have cert := fun x => barrier_step (hg x) zero_lt_one (hφ x) (hb x) (hc x) (hb' x) (hc' x)
  have hsum : ∀ x, ∑ i, p x i = 1 := fun x => (cert x).2.2.1
  have hstep := fun x i => (cert x).2.2.2 i
  have hpos : ∀ x i, 0 < p x i := fun x i => (hstep x i).1
  have he : ∀ x i, p x i * t x i = 1 / (φ + 1 / 1) := fun x i => (hstep x i).2.2.1
  refine ⟨p, t, ?_, fun next x => ⟨pathMass_pos next p hpos x n,
    pathMass_sum next p hsum x n, fun a => ?_⟩⟩
  · intro x i
    obtain ⟨_, ht, _, hl, _, hu⟩ := hstep x i
    exact ⟨ht, hl, hu⟩
  · have hav := outcome_average next p t hsum he x n d a
    rw [mul_one] at hav
    exact hav.trans ((congrArg (fun m => success d φ m 1) hn).trans (success_sqrt hd hk))

end
end NCV.BarrierXIII
