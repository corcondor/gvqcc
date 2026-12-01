import Std
namespace GlobalRadical

abbrev State := Nat → Bool
abbrev Row := List Nat
def add (x d : State) : State := fun i => x i ^^ d i
def dot : Row → State → Bool
  | [], _ => false
  | i :: r, x => x i ^^ dot r x

theorem xor_interchange (a b c d : Bool) :
    ((a ^^ b) ^^ (c ^^ d)) = ((a ^^ c) ^^ (b ^^ d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem dot_add (r : Row) (x d : State) :
    dot r (add x d) = (dot r x ^^ dot r d) := by
  induction r with
  | nil => rfl
  | cons i r ih =>
    simp only [dot, add, ih]
    exact xor_interchange (x i) (d i) (dot r x) (dot r d)

structure Atom where
  l : Row
  r : Row
  lc : Bool
  rc : Bool

def atom (t : Atom) (x : State) : Bool :=
  (dot t.l x ^^ t.lc) && (dot t.r x ^^ t.rc)
def polarAtom (t : Atom) (x d : State) : Bool :=
  ((dot t.l x) && (dot t.r d)) ^^ ((dot t.r x) && (dot t.l d))
def constAtom (t : Atom) (d : State) : Bool :=
  ((t.lc && dot t.r d) ^^ (t.rc && dot t.l d)) ^^ (dot t.l d && dot t.r d)

theorem atom_identity (a b c e u v : Bool) :
    ((((a ^^ u) ^^ c) && ((b ^^ v) ^^ e)) ^^ ((a ^^ c) && (b ^^ e))) =
      (((a && v) ^^ (b && u)) ^^ (((c && v) ^^ (e && u)) ^^ (u && v))) := by
  cases a <;> cases b <;> cases c <;> cases e <;> cases u <;> cases v <;> decide

theorem atom_diff (t : Atom) (x d : State) :
    (atom t (add x d) ^^ atom t x) =
      (polarAtom t x d ^^ constAtom t d) := by
  unfold atom polarAtom constAtom
  rw [dot_add, dot_add]
  exact atom_identity _ _ _ _ _ _

def quad : List Atom → State → Bool
  | [], _ => false
  | t :: ts, x => atom t x ^^ quad ts x
def polar : List Atom → State → State → Bool
  | [], _, _ => false
  | t :: ts, x, d => polarAtom t x d ^^ polar ts x d
def constant : List Atom → State → Bool
  | [], _ => false
  | t :: ts, d => constAtom t d ^^ constant ts d

theorem quad_diff (ts : List Atom) (x d : State) :
    (quad ts (add x d) ^^ quad ts x) =
      (polar ts x d ^^ constant ts d) := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    simp only [quad, polar, constant]
    calc
      _ = ((atom t (add x d) ^^ atom t x) ^^ (quad ts (add x d) ^^ quad ts x)) := xor_interchange _ _ _ _
      _ = ((polarAtom t x d ^^ constAtom t d) ^^ (polar ts x d ^^ constant ts d)) := by rw [atom_diff, ih]
      _ = _ := xor_interchange _ _ _ _

theorem radical_constant (ts : List Atom) (d : State)
    (h : ∀ x, polar ts x d = false) (x : State) :
    (quad ts (add x d) ^^ quad ts x) = constant ts d := by
  rw [quad_diff, h x] <;> cases constant ts d <;> rfl

theorem recoded_measure (x k p : Bool) (h : (x ^^ k) = p) :
    x = (p ^^ k) := by
  cases x <;> cases k <;> cases p <;> simp_all

/-- Valid with a retained-coordinate-dependent derivative, not just a constant. -/
theorem cofactor_identity (f : Bool → Bool) (x : Bool) :
    f x = (f false ^^ (x && (f false ^^ f true))) := by
  cases x <;> cases h0 : f false <;> cases h1 : f true <;> decide

theorem substitute_certificate (f : Bool → Bool) (x k p : Bool)
    (h : (x ^^ k) = p) :
    f x = (f false ^^ ((p ^^ k) && (f false ^^ f true))) := by
  calc
    f x = f (p ^^ k) := congrArg f (recoded_measure x k p h)
    _ = _ := cofactor_identity f (p ^^ k)

/-- Constant-derivative substitution is the scalar law used per output row. -/
theorem section_transport (q x k p b : Bool) (h : (x ^^ k) = p) :
    (q ^^ (b && x)) = (q ^^ (b && (p ^^ k))) := by
  rw [recoded_measure x k p h]

theorem phase_repay (m measured certificate : Bool) (h : measured = certificate) :
    ((m && measured) ^^ (m && certificate)) = false := by
  rw [h]
  cases m <;> cases certificate <;> decide

theorem idempotent_degree_drop (a b : Bool) :
    (a && (a && b)) = (a && b) := by
  cases a <;> cases b <;> decide

theorem cubic_cancel (a b c d : Bool) :
    ((a && b) && (c ^^ d)) ^^ ((a && b) && c) = ((a && b) && d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem score_budget (removed added : Nat) (h : removed ≤ 3262) :
    3262 - removed + added ≤ 3260 ↔ added + 2 ≤ removed := by omega

#print axioms dot_add
#print axioms atom_identity
#print axioms atom_diff
#print axioms quad_diff
#print axioms radical_constant
#print axioms recoded_measure
#print axioms cofactor_identity
#print axioms substitute_certificate
#print axioms section_transport
#print axioms phase_repay
#print axioms idempotent_degree_drop
#print axioms cubic_cancel
#print axioms score_budget
end GlobalRadical
