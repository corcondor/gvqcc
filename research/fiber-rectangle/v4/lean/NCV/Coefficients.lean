import NCV.Polynomial
import NCV.Witnesses
import NCV.CoefficientsSmall
import NCV.CoefficientsLarge

namespace NCV.Tour

/-- The directed-arc recurrence gives equal totals for each length of the witness pair. -/
theorem pair_eval (n j : ℕ) (hn : 8 ≤ n) (hj : 3 ≤ j) (hjn : j ≤ n) :
    eval (expansion (NCV.Witnesses.pair n).1) n j =
    eval (expansion (NCV.Witnesses.pair n).2) n j := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hj
  have hmem : 3 + k ∈ List.range (n + 1) := List.mem_range.mpr (Nat.lt_succ_of_le hjn)
  obtain rfl | rfl | rfl | rfl | h12 : n = 8 ∨ n = 9 ∨ n = 10 ∨ n = 11 ∨ 12 ≤ n := by omega
  · exact List.map_inj_left.mp coefficients8 _ hmem
  · exact List.map_inj_left.mp coefficients9 _ hmem
  · exact List.map_inj_left.mp coefficients10 _ hmem
  · exact List.map_inj_left.mp coefficients11 _ hmem
  · simp only [Witnesses.pair, if_neg (show n ≠ 8 by omega), if_neg (show n ≠ 9 by omega),
      if_neg (show n ≠ 10 by omega), if_neg (show n ≠ 11 by omega), coefficients_tree]

end NCV.Tour
