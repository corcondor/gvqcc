import Std
set_option warningAsError true
namespace PolarSSA
def decode (p r : Bool) : Bool := p ^^ r
def guard (x neg : Bool) : Bool := x ^^ neg
def flip (x : Bool) : Bool := !x
def write (g old v : Bool) : Bool := if g then v else old

theorem virtual_flip (p r : Bool) :
    decode (!p) r = !(decode p r) := by
  cases p <;> cases r <;> decide
theorem guard_polarity (p r neg : Bool) :
    guard r (neg ^^ p) = guard (decode p r) neg := by
  cases p <;> cases r <;> cases neg <;> decide
theorem encoded_set (p v : Bool) : decode p (v ^^ p) = v := by
  cases p <;> cases v <;> decide
theorem guarded_set (p r g v : Bool) :
    decode p (write g r (v ^^ p)) = write g (decode p r) v := by
  cases p <;> cases r <;> cases g <;> cases v <;> decide
theorem guarded_flip (p r g : Bool) :
    decode p (write g r (!r)) = write g (decode p r) (!(decode p r)) := by
  cases p <;> cases r <;> cases g <;> decide
theorem reconcile (entry exit r : Bool) :
    decode entry (r ^^ (entry ^^ exit)) = decode exit r := by
  cases entry <;> cases exit <;> cases r <;> decide
theorem captured_scope_reconcile (g entry exit active inactive : Bool) :
    decode entry (write g inactive (active ^^ (entry ^^ exit))) =
      write g (decode entry inactive) (decode exit active) := by
  cases g <;> cases entry <;> cases exit <;> cases active <;> cases inactive <;> decide
theorem flatten_single_write (outer captured x v : Bool) :
    write outer x (write captured x v) = write (outer && captured) x v := by
  cases outer <;> cases captured <;> cases x <;> cases v <;> decide

abbrev Store := Nat → Bool
def put (s : Store) (i : Nat) (v : Bool) : Store :=
  fun j => if j = i then v else s j
def agree (live : Nat → Prop) (s t : Store) : Prop :=
  ∀ j, live j → s j = t j
def kill (live : Nat → Prop) (i : Nat) : Nat → Prop :=
  fun j => live j ∧ j ≠ i
def add (live : Nat → Prop) (i : Nat) : Nat → Prop :=
  fun j => live j ∨ j = i
def union (a b : Nat → Prop) : Nat → Prop :=
  fun j => a j ∨ b j

theorem dead_write (L : Nat → Prop) (s : Store) (i : Nat) (v : Bool)
    (h : ¬ L i) : agree L (put s i v) s := by
  intro j hj
  have hn : j ≠ i := by
    intro e
    subst j
    exact h hj
  simp [put, hn]

theorem live_const_write (L : Nat → Prop) (s t : Store) (i : Nat) (v : Bool)
    (h : agree (kill L i) s t) : agree L (put s i v) (put t i v) := by
  intro j hj
  by_cases e : j = i
  · simp [put, e]
  · have q := h j ⟨hj,e⟩
    simp [put, e, q]

theorem live_guarded_write (L : Nat → Prop) (s t : Store) (i c : Nat)
    (neg v : Bool) (h : agree (add L c) s t) :
    agree L (put s i (write (guard (s c) neg) (s i) v))
      (put t i (write (guard (t c) neg) (t i) v)) := by
  have hc := h c (Or.inr rfl)
  intro j hj
  have he := h j (Or.inl hj)
  by_cases e : j = i
  · subst j
    simp [put, hc, he]
  · simp [put, e, he]

theorem live_guarded_toggle (L : Nat → Prop) (s t : Store) (i c : Nat)
    (neg : Bool) (h : agree (add L c) s t) :
    agree L (put s i (write (guard (s c) neg) (s i) (!s i)))
      (put t i (write (guard (t c) neg) (t i) (!t i))) := by
  have hc := h c (Or.inr rfl)
  intro j hj
  have he := h j (Or.inl hj)
  by_cases e : j = i
  · subst j
    simp [put, hc, he]
  · simp [put, e, he]

theorem join_active (A L : Nat → Prop) (s t : Store)
    (h : agree (union A L) s t) : agree A s t := by
  intro j hj
  exact h j (Or.inl hj)
theorem join_inactive (A L : Nat → Prop) (s t : Store)
    (h : agree (union A L) s t) : agree L s t := by
  intro j hj
  exact h j (Or.inr hj)
theorem scope_join (A L : Nat → Prop) (s t : Store) (body : Store → Store)
    (c : Nat) (neg : Bool)
    (sound : ∀ x y, agree A x y → agree L (body x) (body y))
    (h : agree (add (union A L) c) s t) :
    agree L (if guard (s c) neg then body s else s)
      (if guard (t c) neg then body t else t) := by
  have hc := h c (Or.inr rfl)
  have hu : agree (union A L) s t := fun j hj => h j (Or.inl hj)
  rw [hc]
  cases guard (t c) neg with
  | false => simpa using join_inactive A L s t hu
  | true => simpa using sound s t (join_active A L s t hu)

/-- Admit a new candidate only after evaluating its exact objective. -/
def admit {α : Type} (score : α → Nat) (a b : α) : α :=
  if score a < score b then b else a
theorem admit_not_worse {α : Type} (score : α → Nat) (a b : α) :
    score a ≤ score (admit score a b) := by
  unfold admit
  split
  · omega
  · omega
theorem portfolio_monotone {α : Type} (score : α → Nat) (xs : List α) (a : α) :
    score a ≤ score (xs.foldl (admit score) a) := by
  induction xs generalizing a with
  | nil => exact Nat.le_refl _
  | cons b bs ih =>
    simp only [List.foldl_cons]
    exact Nat.le_trans (admit_not_worse score a b) (ih (admit score a b))
theorem product_factor (a b c t : Bool) :
    ((t ^^ (a && b)) ^^ (a && c)) = (t ^^ (a && (b ^^ c))) := by
  cases a <;> cases b <;> cases c <;> cases t <;> decide
theorem resource_arithmetic :
    60534117 - 60223651 = (310466 : Nat) ∧
    60945135 - 60898149 = (46986 : Nat) ∧
    498950325 < (499000000 : Nat) ∧
    498957457 < (499000000 : Nat) ∧
    475234 < (699050 : Nat) ∧
    11 + 11 = (22 : Nat) := by decide
#print axioms virtual_flip
#print axioms guard_polarity
#print axioms encoded_set
#print axioms guarded_set
#print axioms guarded_flip
#print axioms reconcile
#print axioms captured_scope_reconcile
#print axioms flatten_single_write
#print axioms dead_write
#print axioms live_const_write
#print axioms live_guarded_write
#print axioms live_guarded_toggle
#print axioms join_active
#print axioms join_inactive
#print axioms scope_join
#print axioms admit_not_worse
#print axioms portfolio_monotone
#print axioms product_factor
#print axioms resource_arithmetic
end PolarSSA
