import Std
namespace GuardOdds

-- A nonzero Toeplitz column has a triangular set of pivots. This lemma
-- encapsulates one back-substitution step: picking the XOR inverse is exact.
theorem pivot_solve (known wanted : Bool) :
    ((known ^^ wanted) ^^ known) = wanted := by
  cases known <;> cases wanted <;> decide

theorem pivot_unique (known x y : Bool)
    (h : (x ^^ known) = (y ^^ known)) : x = y := by
  cases known <;> cases x <;> cases y <;> simp_all

theorem active_and_correct_guard (active hit pre_error : Bool) (ok : pre_error = false) :
    (pre_error ^^ (active && hit)) = (active && hit) := by
  cases active <;> cases hit <;> simp [ok]

theorem data_dominates_guard (failed phase active hit : Bool) (h : failed = true) :
    (failed || (phase ^^ (active && hit))) = true := by simp [h]

#print axioms pivot_solve
#print axioms pivot_unique
#print axioms active_and_correct_guard
#print axioms data_dominates_guard
end GuardOdds
