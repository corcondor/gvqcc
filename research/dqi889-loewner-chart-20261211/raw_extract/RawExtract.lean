import Std.Tactic.BVDecide
import Lean.Elab.Tactic.Omega

namespace GVQCC.RawExtract

theorem dirtyPrefixAnd (old preceding init flag : Bool) :
    ((old ^^ ((preceding ^^ init) && flag)) ^^ (old ^^ (preceding && flag))) =
      (init && flag) := by
  cases old <;> cases preceding <;> cases init <;> cases flag <;> decide

theorem dirtyPrefixStart (old prior firstZero : Bool) :
    (old ^^ (prior && firstZero)) ^^ old = (prior && firstZero) := by
  cases old <;> cases prior <;> cases firstZero <;> decide

def prefixMasks (m : Nat → BitVec 6) : Nat → BitVec 6
  | 0 => m 0
  | n+1 => prefixMasks m n ^^^ (m n ^^^ m (n+1))

theorem prefixMasks_terminate (m : Nat → BitVec 6) (n : Nat) :
    prefixMasks m n = m n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [prefixMasks, ih]
    generalize m n = a
    generalize m (n+1) = b
    bv_decide

theorem prefixMasks_empty_row (m : Nat → BitVec 6) (r : Nat) :
    prefixMasks m r ^^^ m r = 0 := by
  rw [prefixMasks_terminate]
  generalize m r = a
  bv_decide

/-- When the target index is in a descending band, the Frobenius source
    stays below that band. The other source is handled by the within-band
    pass precisely when it belongs to the band. -/
theorem stride2_source (j k stop : Nat) (hj : j < stop) (hk : 2*k ≤ j) :
    k < (stop+1)/2 := by omega

theorem stride4_source (j k stop : Nat) (hj : j < stop) (hk : 4*k ≤ j) :
    k < (stop+3)/4 := by omega

theorem stride16_source (j k stop : Nat) (hj : j < stop) (hk : 16*k ≤ j) :
    k < (stop+15)/16 := by omega

theorem unit_length_range (row rank target : Nat) (hr : rank ≤ row)
    (ht : target ≤ row) : target ≤ 2*row-rank := by omega

theorem cross_band_reindex (j stride k other : Nat) (h : j = stride*k+other) :
    j-stride*k = other := by omega

end GVQCC.RawExtract

#print axioms GVQCC.RawExtract.dirtyPrefixAnd
#print axioms GVQCC.RawExtract.dirtyPrefixStart
#print axioms GVQCC.RawExtract.prefixMasks_terminate
#print axioms GVQCC.RawExtract.prefixMasks_empty_row
#print axioms GVQCC.RawExtract.stride2_source
#print axioms GVQCC.RawExtract.stride4_source
#print axioms GVQCC.RawExtract.stride16_source
#print axioms GVQCC.RawExtract.unit_length_range
#print axioms GVQCC.RawExtract.cross_band_reindex
