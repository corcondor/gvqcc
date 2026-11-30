import Std

namespace OutputKernelLift

abbrev State := Nat → Bool
abbrev Row := List Nat

def evalRow : Row → State → Bool
  | [], _ => false
  | i :: r, x => x i ^^ evalRow r x

theorem xor_interchange (a b c d : Bool) :
    ((a ^^ b) ^^ (c ^^ d)) = ((a ^^ c) ^^ (b ^^ d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem xor_false' (a : Bool) : (a ^^ false) = a := by
  cases a <;> decide

theorem evalRow_xor (r : Row) (x y : State) :
    evalRow r (fun i => x i ^^ y i) = (evalRow r x ^^ evalRow r y) := by
  induction r with
  | nil => rfl
  | cons i r ih =>
    simp only [evalRow, ih]
    exact xor_interchange (x i) (y i) (evalRow r x) (evalRow r y)

/-- Each output row annihilates the leakage vector. The residue is permitted
    to be nonzero in individual products; no per-product containment premise. -/
theorem leakage_annihilation (r : Row) (x leak : State)
    (h : evalRow r leak = false) :
    evalRow r (fun i => x i ^^ leak i) = evalRow r x := by
  rw [evalRow_xor, h, xor_false']

theorem all_output_rows (rows : Nat → Row) (x leak : State)
    (h : ∀ j, evalRow (rows j) leak = false) :
    (fun j => evalRow (rows j) (fun i => x i ^^ leak i)) =
      (fun j => evalRow (rows j) x) := by
  funext j
  exact leakage_annihilation (rows j) x leak (h j)

/-- Affine right-factor lift within a fixed left-factor multiplication map. -/
theorem coset_lift (a b u : Bool) :
    (a && (b ^^ u)) = ((a && b) ^^ (a && u)) := by
  cases a <;> cases b <;> cases u <;> decide

theorem same_residue_difference (x y l : Bool) :
    ((x ^^ l) ^^ (y ^^ l)) = (x ^^ y) := by
  cases x <;> cases y <;> cases l <;> decide

/-- A minimal three-column dependency reduces the required coordinates to
    two differences. This proves the output identity, not their realizability. -/
theorem three_to_two (a b p q r : Bool) :
    (((a && p) ^^ (b && q)) ^^ ((a ^^ b) && r)) =
      ((a && (p ^^ r)) ^^ (b && (q ^^ r))) := by
  cases a <;> cases b <;> cases p <;> cases q <;> cases r <;> decide

theorem four_to_three (a b c p q r s : Bool) :
    ((((a && p) ^^ (b && q)) ^^ (c && r)) ^^
      (((a ^^ b) ^^ c) && s)) =
      (((a && (p ^^ s)) ^^ (b && (q ^^ s))) ^^ (c && (r ^^ s))) := by
  cases a <;> cases b <;> cases c <;> cases p <;> cases q <;> cases r <;> cases s <;> decide

/-- Four realizable products with one common leakage direction. The three
    differences span the required output quotient if the rank certificate
    holds. This Boolean identity is pointwise in every input and coefficient. -/
theorem four_atom_shared_leakage (a b c p q r s l : Bool) :
    ((((a && (p ^^ l)) ^^ (b && (q ^^ l))) ^^ (c && (r ^^ l))) ^^
      (((a ^^ b) ^^ c) && (s ^^ l))) =
      (((a && (p ^^ s)) ^^ (b && (q ^^ s))) ^^ (c && (r ^^ s))) := by
  cases a <;> cases b <;> cases c <;> cases p <;> cases q <;> cases r <;> cases s <;> cases l <;> decide

/-- Given a checked physical seam, downstream phase is unchanged for the
    same history. The seam premise includes every live wire. -/
theorem phase_splice {S H : Type} (old new : S → S)
    (suffix : S → H → Bool) (x : S) (h : H)
    (agree : old x = new x) :
    suffix (old x) h = suffix (new x) h := by
  rw [agree]

/-- Exact preservation of the returned data as well as conditional phase. -/
theorem full_splice {S H : Type} (old new : S → S)
    (suffix : S → H → S × Bool) (x : S) (h : H)
    (agree : old x = new x) :
    suffix (old x) h = suffix (new x) h := by
  rw [agree]

theorem chemistry_budget (other : Nat) :
    3262 - other ≤ 3260 ↔ 2 ≤ other := by omega

#print axioms evalRow_xor
#print axioms leakage_annihilation
#print axioms all_output_rows
#print axioms coset_lift
#print axioms same_residue_difference
#print axioms three_to_two
#print axioms four_to_three
#print axioms four_atom_shared_leakage
#print axioms phase_splice
#print axioms full_splice
#print axioms chemistry_budget
end OutputKernelLift
