/- A fixed projection of a coefficient product has the adjacent-shift law. -/

theorem coefficientShift {G : Type} (output : Nat → G) (i j : Nat) :
    output (i + (j + 1)) = output ((i + 1) + j) := by
  calc
    output (i + (j + 1)) = output (i + (1 + j)) :=
      congrArg (fun n => output (i + n)) (Nat.add_comm j 1)
    _ = output ((i + 1) + j) := congrArg output (Nat.add_assoc i 1 j).symm

theorem shiftWithoutDuplicatingCoefficient {G : Type}
    (slice : Nat → Nat → G) (output : Nat → G)
    (factors : ∀ i j, slice i j = output (i + j)) (i j : Nat) :
    slice i (j + 1) = slice (i + 1) j := by
  calc
    slice i (j + 1) = output (i + (j + 1)) := factors i (j + 1)
    _ = output ((i + 1) + j) := coefficientShift output i j
    _ = slice (i + 1) j := (factors (i + 1) j).symm

#print axioms coefficientShift
#print axioms shiftWithoutDuplicatingCoefficient
