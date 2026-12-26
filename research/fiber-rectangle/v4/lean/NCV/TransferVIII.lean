import Mathlib.LinearAlgebra.Matrix.FiniteDimensional
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Dimension.StrongRankCondition
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.Pigeonhole

/-!
Finite transfer matrices: from two injective actions with disjoint images to
exponentially many distinct scalar traces, with one fixed closing probe on an
infinite subsequence. The hypotheses concern unnormalised actions (e.g. on a
positive cone). No graph realisation or spectral limit is assumed as an axiom.
-/
noncomputable section
namespace NCV.TransferVIII
open Finset Matrix
variable {ι : Type*} [Fintype ι]

/-- The real trace pairing detects a matrix by its transpose. -/
theorem trace_mul_transpose_eq_zero {D : Matrix ι ι ℝ} (h : trace (D * Dᵀ) = 0) :
    D = 0 := by
  simp only [trace, diag_apply, mul_apply, transpose_apply] at h
  have rows := (sum_eq_zero_iff_of_nonneg (fun i _ =>
    sum_nonneg (fun j _ => mul_self_nonneg (D i j)))).mp h
  exact Matrix.ext fun i j =>
    (sum_mul_self_eq_zero_iff univ (D i)).mp (rows i (mem_univ i)) j (mem_univ j)

/-- No need to test against all matrices, or to include the identity among
probes. It suffices to span the transpose of the difference. -/
theorem trace_separates {M N : Matrix ι ι ℝ} {T : Set (Matrix ι ι ℝ)}
    (h : (M - N)ᵀ ∈ Submodule.span ℝ T) (hne : M ≠ N) :
    ∃ P ∈ T, trace (M * P) ≠ trace (N * P) := by
  by_contra! heq
  apply hne
  apply sub_eq_zero.mp
  apply trace_mul_transpose_eq_zero
  refine Submodule.span_induction (p := fun P _ => trace ((M - N) * P) = 0) ?_ ?_ ?_ ?_ h
  · intro P hP
    rw [Matrix.sub_mul, trace_sub, heq P hP, sub_self]
  · simp only [Matrix.mul_zero, trace_zero]
  · intro A B _ _ ha hb
    rw [Matrix.mul_add, trace_add, ha, hb, add_zero]
  · intro a A _ ha
    rw [Matrix.mul_smul, trace_smul, ha, smul_zero]

/-- A single finite set of actual elements of a transpose-closed family
separates the entire family, even if it is infinite. -/
theorem finite_probes (S : Set (Matrix ι ι ℝ)) (ht : ∀ M ∈ S, Mᵀ ∈ S) :
    ∃ T : Finset (Matrix ι ι ℝ), ↑T ⊆ S ∧ T.card = Module.finrank ℝ (Submodule.span ℝ S) ∧
      ∀ M ∈ S, ∀ N ∈ S, M ≠ N → ∃ P ∈ T, trace (M * P) ≠ trace (N * P) := by
  obtain ⟨T, hs, hc, he, _⟩ := Submodule.exists_finset_span_eq_linearIndepOn ℝ S
  refine ⟨T, hs, hc, ?_⟩
  intro M hM N hN hne
  refine trace_separates (T := ↑T) ?_ hne
  rw [he, transpose_sub]
  exact Submodule.sub_mem _ (Submodule.subset_span (ht M hM)) (Submodule.subset_span (ht N hN))

/-- A tuple of scalar observations separating all inputs must have at least
one coordinate with a large image. -/
theorem large_coordinate {α β : Type*} [Fintype α] [Fintype β] [Nonempty β]
    (f : α → β → ℝ) (hf : Function.Injective f) :
    ∃ b, Fintype.card α ≤ (univ.image (fun a => f a b)).card ^ Fintype.card β := by
  classical
  let R (b : β) := univ.image (fun a => f a b)
  let g : α → ∀ b, ↥(R b) := fun a b => ⟨f a b, mem_image_of_mem _ (mem_univ a)⟩
  have hg : Function.Injective g := fun _ _ h =>
    hf (funext fun b => congrArg Subtype.val (congrFun h b))
  obtain ⟨b, _, hb⟩ := exists_max_image univ (fun i => (R i).card) univ_nonempty
  refine ⟨b, ?_⟩
  calc
    Fintype.card α ≤ Fintype.card (∀ i, ↥(R i)) := Fintype.card_le_of_injective g hg
    _ = ∏ i, (R i).card := by simp only [Fintype.card_pi, Fintype.card_coe]
    _ ≤ ∏ _i : β, (R b).card := prod_le_prod (fun _ _ => Nat.zero_le _) hb
    _ = (R b).card ^ Fintype.card β := by rw [prod_const, card_univ]

variable [DecidableEq ι]

/-- Ordinary left-to-right product of a binary word of a prescribed length. -/
def word (A : Bool → Matrix ι ι ℝ) : (m : ℕ) → (Fin m → Bool) → Matrix ι ι ℝ
  | 0, _ => 1
  | m + 1, w => A (w 0) * word A m (Fin.tail w)

/-- Disjoint images recover the first letter, injectivity recovers the tail.
The cone `C` need not contain zero, and no normalisation is required. -/
theorem word_injective (A : Bool → Matrix ι ι ℝ) (C : Set (ι → ℝ)) (hc : C.Nonempty)
    (hmap : ∀ b, Set.MapsTo (A b).mulVec C C)
    (hinj : ∀ b, Set.InjOn (A b).mulVec C)
    (hsep : ∀ b c, b ≠ c → Disjoint ((A b).mulVec '' C) ((A c).mulVec '' C))
    (m : ℕ) : Function.Injective (word A m) := by
  obtain ⟨x, hx⟩ := hc
  have mem (n : ℕ) (u : Fin n → Bool) : word A n u *ᵥ x ∈ C := by
    induction n with
    | zero => simpa only [word, one_mulVec] using hx
    | succ n ih =>
      rw [word, ← mulVec_mulVec]
      exact hmap _ (ih _)
  have inj (n : ℕ) : Function.Injective (fun u => word A n u *ᵥ x) := by
    induction n with
    | zero => exact fun u v _ => funext fun i => Fin.elim0 i
    | succ n ih =>
      intro u v h
      simp only [word, ← mulVec_mulVec] at h
      have first : u 0 = v 0 := by
        by_contra hne
        exact Set.disjoint_left.mp (hsep _ _ hne) ⟨_, mem n (Fin.tail u), h⟩
          ⟨_, mem n (Fin.tail v), rfl⟩
      rw [first] at h
      have rest := ih (hinj _ (mem n (Fin.tail u)) (mem n (Fin.tail v)) h)
      exact funext (Fin.cases first (fun i => congrFun rest i))
  exact fun _ _ h => inj m (congrArg (fun M => M *ᵥ x) h)

/-- A nonempty product belongs to the multiplicatively closed family of
allowed probes. In particular this does not require `1 ∈ S`. -/
theorem word_mem (S : Set (Matrix ι ι ℝ)) (hmul : ∀ M ∈ S, ∀ N ∈ S, M * N ∈ S)
    (A : Bool → Matrix ι ι ℝ) (hA : ∀ b, A b ∈ S) (m : ℕ) (w : Fin (m+1) → Bool) :
    word A (m+1) w ∈ S := by
  induction m with
  | zero => simpa only [word, Matrix.mul_one] using hA (w 0)
  | succ m ih =>
    rw [word]
    exact hmul _ (hA _) _ (ih _)

/-- Distinct scalar observations made with probe `P` at length `m`. -/
def traceValues (A : Bool → Matrix ι ι ℝ) (P : Matrix ι ι ℝ) (m : ℕ) : Finset ℝ :=
  univ.image (fun w => trace (word A m w * P))

/-- For some *fixed* allowed probe, infinitely many positive lengths `m+1`
have at least `2^((m+1)/d)` distinct traces, written without real powers.
Here `d` is the dimension of the span of the allowed probes. -/
theorem exponential_trace (S : Set (Matrix ι ι ℝ))
    (ht : ∀ M ∈ S, Mᵀ ∈ S) (hmul : ∀ M ∈ S, ∀ N ∈ S, M * N ∈ S)
    (A : Bool → Matrix ι ι ℝ) (hA : ∀ b, A b ∈ S)
    (C : Set (ι → ℝ)) (hc : C.Nonempty)
    (hmap : ∀ b, Set.MapsTo (A b).mulVec C C)
    (hinj : ∀ b, Set.InjOn (A b).mulVec C)
    (hsep : ∀ b c, b ≠ c → Disjoint ((A b).mulVec '' C) ((A c).mulVec '' C)) :
    0 < Module.finrank ℝ (Submodule.span ℝ S) ∧
      ∃ P ∈ S, Set.Infinite {m : ℕ | 2 ^ (m+1) ≤
        (traceValues A P (m+1)).card ^ Module.finrank ℝ (Submodule.span ℝ S)} := by
  classical
  obtain ⟨T, hT, hdim, hdetect⟩ := finite_probes S ht
  have hne : A false ≠ A true := by
    intro he
    obtain ⟨x, hx⟩ := hc
    have h := hsep false true Bool.false_ne_true
    rw [he] at h
    exact Set.disjoint_left.mp h ⟨_, hx, rfl⟩ ⟨_, hx, rfl⟩
  obtain ⟨Q, hQ, _⟩ := hdetect _ (hA false) _ (hA true) hne
  haveI : Nonempty ↥T := ⟨⟨Q, hQ⟩⟩
  rw [← hdim]
  refine ⟨card_pos.mpr ⟨Q, hQ⟩, ?_⟩
  have many (m : ℕ) : ∃ P : ↥T, 2 ^ (m+1) ≤ (traceValues A P (m+1)).card ^ T.card := by
    let f (w : Fin (m+1) → Bool) (P : ↥T) := trace (word A (m+1) w * P.val)
    have hf : Function.Injective f := by
      intro u v he
      apply word_injective A C hc hmap hinj hsep (m+1)
      by_contra hdiff
      obtain ⟨P, hP, hneq⟩ := hdetect _ (word_mem S hmul A hA m u) _
        (word_mem S hmul A hA m v) hdiff
      exact hneq (congrFun he ⟨P, hP⟩)
    obtain ⟨P, hP⟩ := large_coordinate f hf
    refine ⟨P, ?_⟩
    simpa only [Fintype.card_fun, Fintype.card_bool, Fintype.card_fin,
      Fintype.card_coe, traceValues, f] using hP
  choose probe hprobe using many
  obtain ⟨P, hP⟩ := Finite.exists_infinite_fiber probe
  refine ⟨P.val, hT P.property, Set.Infinite.mono ?_ (Set.infinite_coe_iff.mp hP)⟩
  intro m hm
  change probe m = P at hm
  exact hm ▸ hprobe m

end NCV.TransferVIII
