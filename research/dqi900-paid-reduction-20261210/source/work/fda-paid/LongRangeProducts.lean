def applyCnot (target control enabled : Bool) : Bool :=
  target ^^ (control && enabled)

theorem targetUpdatesCommute (target first second : Bool) :
    (target ^^ first) ^^ second = (target ^^ second) ^^ first := by
  cases target <;> cases first <;> cases second <;> decide

theorem repeatedCnotCancels (target control enabled : Bool) :
    applyCnot (applyCnot target control enabled) control enabled = target := by
  cases target <;> cases control <;> cases enabled <;> decide

theorem changingControlConcentrates (target control change enabled : Bool) :
    applyCnot (applyCnot target control enabled) (control ^^ change) enabled =
      applyCnot target change enabled := by
  cases target <;> cases control <;> cases change <;> cases enabled <;> decide

theorem disjointPhaseIsPreserved (target control enabled : Bool)
    (phase : Bool → Bool) (disjoint : phase false = phase true) :
    phase (applyCnot target control enabled) = phase target := by
  have constant : ∀ x y : Bool, phase x = phase y := by
    intro x y
    cases x <;> cases y
    · rfl
    · exact disjoint
    · exact disjoint.symm
    · rfl
  exact constant _ _

#print axioms targetUpdatesCommute
#print axioms repeatedCnotCancels
#print axioms changingControlConcentrates
#print axioms disjointPhaseIsPreserved
