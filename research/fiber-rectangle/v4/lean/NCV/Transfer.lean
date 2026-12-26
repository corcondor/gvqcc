import NCV.Dimension
import NCV.Expansion

/-!
Transport the subset expansion to the very same `negativeVector` used in the
rank proof.  What remains graph-specific is proving that the extension numbers
factor through the chosen labels, and tying an executable histogram to them.
-/
noncomputable section
namespace NCV.Transfer
open Finset NCV.Dimension NCV.Expansion
variable {E : Type*} [DecidableEq E]

def signing (H : Finset E) (e : E) : Bool := decide (e ∈ H)

/-- The weighted number of extensions of F to an element of length j. -/
def contribution (family : Finset (Finset E)) (j : ℕ) (F : Finset E) : ℝ :=
  (-2 : ℝ) ^ (F.card - 1) * extensions (family.filter (fun C => C.card = j)) F

theorem subset_formula (family : Finset (Finset E)) (H : Finset E) (j : ↥(lengths family)) :
    negativeVector family (signing H) j =
      ∑ F ∈ H.powerset.erase ∅, contribution family j.val F := by
  simpa only [negativeVector, character, signing, decide_eq_true_eq, contribution, sign]
    using negative_count (family.filter (fun C => C.card = j.val)) H

variable {I : Type*} [DecidableEq I]

/-- Histogram of labels of nonempty subsets. A residual label can collect all
subsets with zero contribution. -/
def histogram (H : Finset E) (label : Finset E → I) (i : I) : ℕ :=
  ((H.powerset.erase ∅).filter (fun F => label F = i)).card

private theorem collect (H : Finset E) (label : Finset E → I) (T : Finset I)
    (hT : ∀ F ∈ H.powerset.erase ∅, label F ∈ T)
    (weight : I → ℝ) :
    ∑ F ∈ H.powerset.erase ∅, weight (label F) =
      ∑ i ∈ T, (histogram H label i : ℝ) * weight i := by
  rw [← sum_fiberwise_of_maps_to hT]
  refine sum_congr rfl (fun i _ => ?_)
  unfold histogram
  rw [← nsmul_eq_mul, ← sum_const]
  exact sum_congr rfl fun F h => congrArg weight (mem_filter.mp h).2

/-- A profile collision implies equality of the *actual* negative vectors,
provided the indicated extension formula holds. No such formula is postulated
as an axiom. The assumption is a premise of this conditional theorem. -/
theorem profile_transfer (family : Finset (Finset E)) (H K : Finset E)
    (label : Finset E → I) (weight : ℕ → I → ℝ)
    (counts : histogram H label = histogram K label)
    (factor : ∀ j ∈ lengths family, ∀ F ∈ H.powerset.erase ∅ ∪ K.powerset.erase ∅,
      contribution family j F = weight j (label F)) :
    negativeVector family (signing H) = negativeVector family (signing K) := by
  funext j
  let U := H.powerset.erase ∅ ∪ K.powerset.erase ∅
  let T := U.image label
  have eval (A : Finset E) (ha : A.powerset.erase ∅ ⊆ U) :
      negativeVector family (signing A) j =
        ∑ i ∈ T, (histogram A label i : ℝ) * weight j.val i := by
    rw [subset_formula]
    refine Eq.trans ?_ (collect A label T (fun F h => mem_image_of_mem _ (ha h)) (weight j.val))
    exact sum_congr rfl (fun F h => factor _ j.property _ (ha h))
  rw [eval H subset_union_left, eval K subset_union_right, counts]

end NCV.Transfer
