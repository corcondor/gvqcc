import NCV.ReadoutConverseBridge
import NCV.ConverseXIV
/-!
# Exact-protocol relaxation to scalar hard instance branches
-/
namespace NCV.RawRelaxationBridge
open Matrix Finset NCV.ReadoutConverseBridge NCV.ConverseXIV
open scoped Matrix ComplexOrder
noncomputable section

variable {R I Z : Type*} [Fintype R] [Fintype I] [Fintype Z] [DecidableEq I]
variable {d : ℕ}

def successEffect (v : I → Fin d → ℂ) (w : I → ℝ) : Matrix (Fin d) (Fin d) ℂ :=
  ∑ i, w i • outer (v i)

def branchData (v : I → Fin d → ℂ) (w : I → ℝ) : Branch := by
  classical
  exact ⟨(univ.filter fun i => w i ≠ 0).card,
    (1 - successEffect v w).rank,
    (∑ i, w i) / (Fintype.card I : ℝ),
    (successEffect v w).trace.re / (d : ℝ)⟩

def eligibleBranches (v : I → Fin d → ℂ) (rows : ℕ) : Set Branch := by
  classical
  exact {b | ∃ w : I → ℝ, (∀ i, 0 ≤ w i) ∧
    (1-successEffect v w).PosSemidef ∧
    (univ.filter fun i => w i ≠ 0).card + (1-successEffect v w).rank ≤ rows ∧
    b = branchData v w}

/-- The relaxation of exact physical readouts to weighted-frame branches is
unconditional for rank-one target POVMs. This discharges the relaxation part
of HardTargets once a hard rank-one frame has been supplied. It makes no
generic defect or random-matrix claim. -/
theorem exact_protocol_mixture (p : Z → ℝ) (hp : ∀ z, 0 ≤ p z) (hs : ∑ z, p z = 1)
    (V : Z → Matrix R (Fin d) ℂ) (label : Z → R → Option I)
    (v : I → Fin d → ℂ) (hv : ∀ i, v i ≠ 0) (hd : 0 < d)
    (htotal : ∑ i, outer (v i) = 1)
    (hV : ∀ z, (V z)ᴴ * V z = 1) (q : ℝ)
    (h : ∀ i, ∑ z, p z • labelEffect (V z) (label z) i = q • outer (v i)) :
    q ∈ mixtureValues (eligibleBranches v (Fintype.card R)) := by
  classical
  let w (z : Z) : I → ℝ :=
    if hz : 0 < p z then Classical.choose (weighted_raw_weights p hp V label v hv q h z hz)
    else 0
  have hw (z : Z) (hz : 0 < p z) (i : I) :
      0 ≤ w z i ∧ labelEffect (V z) (label z) i = w z i • outer (v i) := by
    simp only [w, dif_pos hz]
    exact Classical.choose_spec (weighted_raw_weights p hp V label v hv q h z hz) i
  have hsuccess (z : Z) (hz : 0 < p z) :
      successEffect v (w z) = ∑ i, labelEffect (V z) (label z) i := by
    unfold successEffect
    apply sum_congr rfl
    intro i _
    exact (hw z hz i).2.symm
  have hbranch (z : Z) (hz : 0 < p z) :
      branchData v (w z) ∈ eligibleBranches v (Fintype.card R) := by
    refine ⟨w z, fun i => (hw z hz i).1, ?_, ?_, rfl⟩
    · have ht := raw_total (V z) (label z)
      rw [hV z, ← hsuccess z hz] at ht
      rw [← eq_sub_of_add_eq' ht]
      exact filtered_psd (V z) (fun r => label z r = none)
    · exact weighted_label_budget (V z) (label z) (fun i => outer (v i))
        (fun i => outer_ne_zero (v i) (hv i)) (w z)
        (fun i => (hw z hz i).2) (hV z)
  have ht := raw_trace_average p V label (fun i => outer (v i)) q hd htotal h
  have htrace : (∑ z, p z * (branchData v (w z)).x) = q := by
    rw [← ht]
    apply sum_congr rfl
    intro z _
    by_cases hz : 0 < p z
    · change p z * ((successEffect v (w z)).trace.re / (d : ℝ)) = _
      rw [hsuccess z hz]
    · have he : p z = 0 := le_antisymm (le_of_not_gt hz) (hp z)
      simp [he]
  let e : Fin (Fintype.card Z) ≃ Z := (Fintype.equivFin Z).symm
  refine ⟨Fintype.card Z, p ∘ e, (fun z => branchData v (w z)) ∘ e,
    fun i => hp _, ?_, fun i hi => hbranch _ hi, ?_⟩
  · exact (e.sum_comp p).trans hs
  · exact htrace.symm.trans (e.sum_comp (fun z => p z * (branchData v (w z)).x)).symm

end
end NCV.RawRelaxationBridge

#print axioms NCV.RawRelaxationBridge.exact_protocol_mixture
