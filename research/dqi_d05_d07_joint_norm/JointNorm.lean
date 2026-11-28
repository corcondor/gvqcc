/- GF(4) norm identities for Gray128 D05--D07.
   Local identities only; no complete KMB equivalence or optimality theorem. -/
namespace DQIJointNorm
structure F4 where
  lo : Bool
  hi : Bool
  deriving DecidableEq
def add (a b : F4) : F4 := ⟨Bool.xor a.lo b.lo, Bool.xor a.hi b.hi⟩
def omega (a : F4) : F4 := ⟨a.hi, Bool.xor a.lo a.hi⟩
def norm (a : F4) : Bool := a.lo || a.hi
def polar (a b : F4) : Bool := Bool.xor (a.lo && b.hi) (a.hi && b.lo)
theorem norm_bits (a : F4) :
    norm a = Bool.xor (Bool.xor a.lo a.hi) (a.lo && a.hi) := by
  cases a with
  | mk x y => cases x <;> cases y <;> decide
theorem omega_cycle (a : F4) : omega (omega (omega a)) = a := by
  cases a with
  | mk x y => cases x <;> cases y <;> decide
theorem omega_norm (a : F4) : norm (omega a) = norm a := by
  cases a with
  | mk x y => cases x <;> cases y <;> decide
theorem norm_polar (a b : F4) :
    norm (add a b) = Bool.xor (Bool.xor (norm a) (norm b)) (polar a b) := by
  cases a with
  | mk x y =>
    cases b with
    | mk u v => cases x <;> cases y <;> cases u <;> cases v <;> decide
theorem projective_line_norm (a b : F4) :
    Bool.xor (Bool.xor (Bool.xor (Bool.xor (norm a) (norm b))
      (norm (add a b))) (norm (add a (omega b))))
      (norm (add a (omega (omega b)))) = false := by
  cases a with
  | mk x y =>
    cases b with
    | mk u v => cases x <;> cases y <;> cases u <;> cases v <;> decide
theorem polar_add_left (a b c : F4) :
    polar (add a b) c = Bool.xor (polar a c) (polar b c) := by
  cases a with
  | mk x y =>
    cases b with
    | mk u v =>
      cases c with
      | mk p q =>
        cases x <;> cases y <;> cases u <;> cases v <;> cases p <;> cases q <;> decide
theorem shared_coordinate (a u : Bool) : Bool.xor a (Bool.xor a u) = u := by
  cases a <;> cases u <;> decide
theorem measured_xor (m x y : Bool) :
    (m && Bool.xor x y) = Bool.xor (m && x) (m && y) := by
  cases m <;> cases x <;> cases y <;> decide
#print axioms norm_bits
#print axioms omega_cycle
#print axioms omega_norm
#print axioms norm_polar
#print axioms projective_line_norm
#print axioms polar_add_left
#print axioms shared_coordinate
#print axioms measured_xor
end DQIJointNorm
