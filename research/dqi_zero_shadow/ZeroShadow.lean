import Std
namespace GVQCC.ZeroShadow

/-- Independent shadow and actual states undergo the same deterministic
step once the classical guard and measurement outcome are supplied. -/
def replay {S : Type} (step : S → Bool × Bool → S) (s : S)
    (coins : List (Bool × Bool)) : S :=
  coins.foldl step s

theorem replay_congruence {S : Type} (step : S → Bool × Bool → S)
    (s t : S) (h : s = t) (coins : List (Bool × Bool)) :
    replay step s coins = replay step t coins := by
  rw [h]

/-- An X measurement of an AND-computed ancilla contributes its outcome
times the computed value; conditional CZ exactly repays that phase. -/
theorem hmr_and_debt (a b m : Bool) :
    ((m && (a && b)) ^^ ((m && a) && b)) = false := by
  cases a <;> cases b <;> cases m <;> rfl

theorem guarded_phase_repay (actual shadow zero : Bool)
    (h : zero = true → actual = shadow) :
    zero = true → (actual ^^ (zero && shadow)) = false := by
  intro z
  have eq := h z
  cases zero <;> cases actual <;> cases shadow <;> simp_all

theorem nonzero_phase_unchanged (actual shadow : Bool) :
    (actual ^^ (false && shadow)) = actual := by
  cases actual <;> cases shadow <;> rfl

theorem dirty_target_cancel (a b t : Bool) :
    ((t ^^ (a && b)) ^^ (a && b)) = t := by
  cases a <;> cases b <;> cases t <;> rfl

theorem shadow_cx (guard a t : Bool) :
    (if guard then t ^^ a else t) = (t ^^ (guard && a)) := by
  cases guard <;> cases a <;> cases t <;> rfl

theorem shadow_ccx (guard a b t : Bool) :
    (if guard then t ^^ (a && b) else t) =
       (t ^^ (guard && a && b)) := by
  cases guard <;> cases a <;> cases b <;> cases t <;> rfl

theorem shadow_hmr_phase (guard m a : Bool) :
    (if guard then m && a else false) = (guard && m && a) := by
  cases guard <;> cases m <;> cases a <;> rfl

theorem shadow_hmr_value (guard a : Bool) :
    (if guard then false else a) = (!guard && a) := by
  cases guard <;> cases a <;> rfl

/-- Zero test as an AND over complemented bits. -/
def allZero (xs : List Bool) : Bool :=
  xs.foldr (fun x b => !x && b) true

theorem allZero_append (xs ys : List Bool) :
    allZero (xs ++ ys) = (allZero xs && allZero ys) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [allZero, List.cons_append, List.foldr_cons] at *
    rw [ih]
    cases x <;> cases List.foldr (fun x b : Bool => !x && b) true xs <;>
      cases List.foldr (fun x b : Bool => !x && b) true ys <;> rfl

#print axioms replay_congruence
#print axioms hmr_and_debt
#print axioms guarded_phase_repay
#print axioms nonzero_phase_unchanged
#print axioms dirty_target_cancel
#print axioms shadow_cx
#print axioms shadow_ccx
#print axioms shadow_hmr_phase
#print axioms shadow_hmr_value
#print axioms allZero_append
end GVQCC.ZeroShadow
