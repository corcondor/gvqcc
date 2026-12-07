import Init

namespace PredicatedOverwrite

def observe (live x : Bool) : Option Bool := if live then some x else none
def write (g old v : Bool) : Bool := if g then v else old
def bx (a b : Bool) : Bool := Bool.xor a b

-- Eliding a write is valid when its active path is contained in deadness.
theorem dropWrite (g dead old v : Bool) (h : (g && !dead) = false) :
    observe (!dead) (write g old v) = observe (!dead) old := by
  cases g <;> cases dead <;> cases old <;> cases v <;> simp_all [observe, write]

-- A previous value is unobservable either on an overwrite path or on a
-- path already known dead. For a read, the read path must be excluded.
theorem overwriteDead (g dead old old' v : Bool) :
    observe (!(g || dead)) old = observe (!(g || dead)) old' →
      observe (!dead) (write g old v) = observe (!dead) (write g old' v) := by
  cases g <;> cases dead <;> cases old <;> cases old' <;> cases v <;>
    simp_all [observe, write]

theorem readExclude (g dead : Bool) :
    ((dead && !g) && g) = false := by cases g <;> cases dead <;> decide

theorem oppositeCubes (common lit : Bool) :
    ((common && lit) || (common && !lit)) = common := by
  cases common <;> cases lit <;> decide

theorem narrowerRead (dead g lit : Bool) (h : (g && !lit) = false) :
    ((dead && !lit) && g) = false := by
  cases dead <;> cases g <;> cases lit <;> simp_all

theorem guardedBranchJoin (active readIn readOut : Bool) :
    ((active && readIn) || (!active && readOut)) =
      (if active then readIn else readOut) := by
  cases active <;> cases readIn <;> cases readOut <;> decide

-- Previously proved temporal-product identities, not a new synthesis claim.
theorem hmrDebt (phase x p r : Bool) :
    bx (bx phase (bx x p && r)) (p && r) = bx phase (x && r) := by
  cases phase <;> cases x <;> cases p <;> cases r <;> decide

theorem encodedFanout (x y p : Bool) : bx (bx y x) (bx x p) = bx y p := by
  cases x <;> cases y <;> cases p <;> decide

-- Fourth endpoint: the two difference coordinates are both p. The three
-- CNOTs transport the difference to the target, under the upstream seam
-- endpoint relation, which is a separate circuit certificate. This checks
-- only linear differences, not the actual endpoint relation.
theorem closeAliasDifference (p : Bool) :
    let a := p
    let b := p
    let t := false
    let t' := bx t a
    let b' := bx b t'
    let a' := bx a t'
    b' = false ∧ a' = false ∧ t' = p := by
  cases p <;> decide

theorem resourceCounts :
    (318485 : Nat) - 4 = 318481 ∧
    (159078348 : Nat) - 57696 + 10 - 20 = 159020642 := by decide

#print axioms dropWrite
#print axioms overwriteDead
#print axioms readExclude
#print axioms oppositeCubes
#print axioms narrowerRead
#print axioms guardedBranchJoin
#print axioms hmrDebt
#print axioms encodedFanout
#print axioms closeAliasDifference
#print axioms resourceCounts
end PredicatedOverwrite
