import Init

/- Local gate identities only. This file does not prove the Padé transform,
   variable-degree scheduling, resource bounds, or a complete DQI circuit. -/

theorem xor_and_update_involutive (a b t : Bool) :
    ((t ^^ (a && b)) ^^ (a && b)) = t := by
  cases a <;> cases b <;> cases t <;> decide

-- Conjugation by a CNOT fans a single CCX into two dirty output bits.
theorem dirty_fanout (a b u v : Bool) :
    ((v ^^ u) ^^ (u ^^ (a && b))) = (v ^^ (a && b)) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

-- X-basis measurement of t=a*b adds m*t; a CZ controlled by m repays it.
theorem hmr_and_phase_repaid (a b m : Bool) :
    ((m && (a && b)) ^^ ((m && a) && b)) = false := by
  cases a <;> cases b <;> cases m <;> decide

def execute {α : Type} (gs : List (α → α)) (x : α) : α :=
  gs.foldl (fun s g => g s) x

theorem execute_append {α : Type} (gs hs : List (α → α)) (x : α) :
    execute (gs ++ hs) x = execute hs (execute gs x) := by
  simp [execute, List.foldl_append]

theorem reverse_cancels {α : Type} (gs : List (α → α))
    (h : ∀ g ∈ gs, ∀ x, g (g x) = x) (x : α) :
    execute gs.reverse (execute gs x) = x := by
  induction gs generalizing x with
  | nil => rfl
  | cons g gs ih =>
    have hg : ∀ y, g (g y) = y := h g (by simp)
    have ht : ∀ f ∈ gs, ∀ y, f (f y) = y := by
      intro f hf
      exact h f (by simp [hf])
    simp only [List.reverse_cons, execute_append]
    change g (execute gs.reverse (execute gs (g x))) = x
    rw [ih ht, hg]

#print axioms xor_and_update_involutive
#print axioms dirty_fanout
#print axioms hmr_and_phase_repaid
#print axioms reverse_cancels
