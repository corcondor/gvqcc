import Mathlib

namespace GVQCC.SharedGhostPhase
variable {K : Type*} [CommSemiring K]

/-- Coefficients in ascending order; return the two coefficients of the
remainder modulo X² + l X + k in characteristic two. -/
def residue (k l : K) : List K → K × K
  | [] => (0, 0)
  | c :: cs =>
    let z := residue k l cs
    (c + k*z.2, z.1 + l*z.2)

/-- Pair a list of coefficients with a companion-recurrence sequence. -/
def momentPair (k l : K) : List K → K → K → K
  | [], _, _ => 0
  | c :: cs, x, y => c*x + momentPair k l cs y (k*x+l*y)

theorem residue_pairing (k l : K) (cs : List K) (x y : K) :
    momentPair k l cs x y =
      (residue k l cs).1*x + (residue k l cs).2*y := by
  induction cs generalizing x y with
  | nil => simp [momentPair, residue]
  | cons c cs ih =>
    simp only [momentPair, residue]
    rw [ih]
    ring

theorem residue_add_pairing (k l : K) (cs : List K) (x y a b : K) :
    momentPair k l cs (x+a) (y+b) =
      momentPair k l cs x y + momentPair k l cs a b := by
  simp only [residue_pairing]
  ring

theorem guarded_update_twice (f s t : Bool) :
    ((t ^^ (f && s)) ^^ (f && s)) = t := by
  cases f <;> cases s <;> cases t <;> rfl

theorem phase_via_target (f s t m : Bool) :
    ((m && t) ^^ (m && (t ^^ (f && s)))) =
      (m && (f && s)) := by
  cases f <;> cases s <;> cases t <;> cases m <;> rfl

theorem measured_debt (r actual predicted : Bool) :
    ((r && actual) ^^ (r && predicted)) =
      (r && (actual ^^ predicted)) := by
  cases r <;> cases actual <;> cases predicted <;> rfl

theorem pooled_mask (a b x y f : Bool) :
    ((a && f && x) ^^ (b && f && y)) =
      (f && ((a && x) ^^ (b && y))) := by
  cases a <;> cases b <;> cases x <;> cases y <;> cases f <;> rfl

/-- A deterministic suffix on equal complete states cannot restore unequal inputs. -/
theorem collision_no_recovery {S T : Type*} (decode : S → T)
    (restore : T → S) (x y : S) (different : x ≠ y)
    (same : decode x = decode y) :
    ¬ (restore (decode x) = x ∧ restore (decode y) = y) := by
  intro h
  exact different (h.1.symm.trans ((congrArg restore same).trans h.2))

#print axioms residue_pairing
#print axioms residue_add_pairing
#print axioms guarded_update_twice
#print axioms phase_via_target
#print axioms measured_debt
#print axioms pooled_mask
#print axioms collision_no_recovery
end GVQCC.SharedGhostPhase
