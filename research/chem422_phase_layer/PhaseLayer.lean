import Std

namespace PhaseLayer

abbrev State := Nat → Bool
abbrev Row := List Nat

def evalRow : Row → State → Bool
  | [], _ => false
  | i :: is, x => x i ^^ evalRow is x

theorem xor_assoc (a b c : Bool) :
    ((a ^^ b) ^^ c) = (a ^^ (b ^^ c)) := by
  cases a <;> cases b <;> cases c <;> decide

theorem xor_interchange (a b c d : Bool) :
    ((a ^^ b) ^^ (c ^^ d)) = ((a ^^ c) ^^ (b ^^ d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem xor_self (a : Bool) : (a ^^ a) = false := by
  cases a <;> decide

theorem eval_append (a b : Row) (x : State) :
    evalRow (a ++ b) x = (evalRow a x ^^ evalRow b x) := by
  induction a with
  | nil => simp [evalRow]
  | cons i is ih =>
    simp only [List.cons_append, evalRow, ih]
    exact (xor_assoc (x i) (evalRow is x) (evalRow b x)).symm

theorem eval_xor (r : Row) (x y : State) :
    evalRow r (fun i => x i ^^ y i) = (evalRow r x ^^ evalRow r y) := by
  induction r with
  | nil => rfl
  | cons i is ih =>
    simp only [evalRow, ih]
    exact xor_interchange (x i) (y i) (evalRow is x) (evalRow is y)

theorem eval_congr (r : Row) (x y : State)
    (h : ∀ i, i ∈ r → x i = y i) : evalRow r x = evalRow r y := by
  induction r with
  | nil => rfl
  | cons i is ih =>
    have hi := h i (by simp)
    have hr : ∀ j, j ∈ is → x j = y j := by
      intro j hj
      exact h j (by simp [hj])
    simp only [evalRow, hi, ih hr]

theorem eval_guard (r : Row) (x : State) (coin : Bool) :
    evalRow r (fun i => coin && x i) = (coin && evalRow r x) := by
  induction r with
  | nil => cases coin <;> rfl
  | cons i is ih =>
    simp only [evalRow, ih]
    generalize hx : x i = a
    generalize hs : evalRow is x = b
    cases coin <;> cases a <;> cases b <;> decide

/-- Recode a layer by any row of a binary matrix. If each old
measurement has an exact correction, the recoded one does also. -/
theorem recoded_value (r : Row) (f correction : State)
    (h : ∀ i, i ∈ r → f i = correction i) :
    evalRow r f = evalRow r correction := eval_congr r f correction h

theorem recoded_hmr (r : Row) (f correction : State) (coin : Bool)
    (h : ∀ i, i ∈ r → f i = correction i) :
    ((coin && evalRow r f) ^^ evalRow r (fun i => coin && correction i)) = false := by
  rw [eval_guard, recoded_value r f correction h]
  exact xor_self _

/-- Pull linear controls through a changing coordinate chart. -/
def pull (a : Nat → Row) : Row → Row
  | [] => []
  | i :: is => a i ++ pull a is

theorem pull_eval (a : Nat → Row) (r : Row) (x : State) :
    evalRow (pull a r) x = evalRow r (fun i => evalRow (a i) x) := by
  induction r with
  | nil => rfl
  | cons i is ih => simp only [pull, eval_append, evalRow, ih]

/-- A pending product can be generated from the retained subspace,
provided both its control forms admit the certified representation. -/
theorem pending_product (a b : Bool) (x : State) (u v : Row)
    (ha : a = evalRow u x) (hb : b = evalRow v x) :
    (a && b) = (evalRow u x && evalRow v x) := by rw [ha, hb]

/-- Dirty output fanout uses one paid product and only linear updates. -/
theorem dirty_fanout (x y p : Bool) :
    ((y ^^ x) ^^ (x ^^ p)) = (y ^^ p) := by
  cases x <;> cases y <;> cases p <;> decide

/-- Two accumulated output updates with unchanged controls commute. -/
theorem shear_commute (x p q : Bool) :
    ((x ^^ p) ^^ q) = ((x ^^ q) ^^ p) := by
  cases x <;> cases p <;> cases q <;> decide

theorem nonlinear_lift (g a b : Bool) :
    ((g ^^ a) && b) = ((g && b) ^^ (a && b)) := by
  cases g <;> cases a <;> cases b <;> decide

/-- A new carrier costs one paid gate; a local saving must exceed it. -/
theorem carrier_budget (old downstream : Nat) :
    downstream + 1 < old ↔ downstream + 2 ≤ old := by omega

/-- The lifted product + compensation does not change the desired
value when its outside residue is carried on a live bit g. -/
theorem carrier_residue (q g x : Bool) :
    ((x ^^ (q ^^ g)) ^^ g) = (x ^^ q) := by
  cases q <;> cases g <;> cases x <;> decide

/-- Exact boundary and phase equality are sufficient for a fixed suffix. -/
theorem splice {S H : Type} (x y : S) (h : x = y)
    (suffix : S → H → S × Bool) (coin : H) :
    suffix x coin = suffix y coin := by rw [h]

#print axioms eval_append
#print axioms eval_xor
#print axioms eval_congr
#print axioms eval_guard
#print axioms recoded_value
#print axioms recoded_hmr
#print axioms pull_eval
#print axioms pending_product
#print axioms dirty_fanout
#print axioms shear_commute
#print axioms nonlinear_lift
#print axioms carrier_budget
#print axioms carrier_residue
#print axioms splice
end PhaseLayer
