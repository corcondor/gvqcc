namespace PhaseLoan

def transpose (a b i : Nat) : Nat :=
  if i = a then b else if i = b then a else i

theorem transpose_twice (a b i : Nat) :
    transpose a b (transpose a b i) = i := by
  by_cases hab : a = b
  · subst b
    by_cases hi : i = a
    · subst i
      simp [transpose]
    · simp [transpose, hi]
  · by_cases ha : i = a
    · subst i
      simp [transpose, Ne.symm hab]
    · by_cases hb : i = b
      · subst i
        simp [transpose, Ne.symm hab]
      · simp [transpose, ha, hb]

theorem joined_phase (predicate outcome released : Bool) :
    (predicate ^^ (outcome && released)) =
      ((outcome && released) ^^ predicate) := by
  cases predicate <;> cases outcome <;> cases released <;> decide

end PhaseLoan
