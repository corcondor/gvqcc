import Mathlib

namespace GVQCC.InvariantRankPad
variable {K : Type*} [CommRing K]

def filtered (s : ℕ → K) (j : ℕ) := s j + s (j+1)

theorem filter_shift (s : ℕ → K) (c : K)
    (h2 : c+c=0) (j : ℕ) :
    filtered (fun i => s i + c) j = filtered s j := by
  unfold filtered
  calc
    _ = (s j + s (j+1)) + (c+c) := by ring
    _ = _ := by rw [h2,add_zero]

theorem shift_twice (s c : K) (h2 : c+c=0) :
    s+c+c=s := by rw [add_assoc,h2,add_zero]

theorem moment_filter_pole (e x : K) (j : ℕ) :
    e*x^j + e*x^(j+1) = e*(1+x)*x^j := by
  rw [pow_succ]
  ring

/-- Any rank predicate computed solely from invariant filtered coordinates
is unchanged by the selected pad. This does not synthesize that predicate. -/
theorem predicate_invariant (s : ℕ → K) (c : K) (h2 : c+c=0)
    (p : (ℕ → K) → Bool) :
    p (filtered (fun i => s i+c)) = p (filtered s) := by
  have h : filtered (fun i => s i+c) = filtered s :=
    funext (filter_shift s c h2)
  rw [h]

theorem phase_repayment (old mask flag : Bool) :
    ((old ^^ (mask && flag)) ^^ (mask && flag)) = old := by
  cases old <;> cases mask <;> cases flag <;> decide

#print axioms filter_shift
#print axioms shift_twice
#print axioms moment_filter_pole
#print axioms predicate_invariant
#print axioms phase_repayment
end GVQCC.InvariantRankPad
