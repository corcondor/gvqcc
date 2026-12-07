import Init
namespace PaidPolar659

def bx (a b : Bool) : Bool := Bool.xor a b

-- Pullback of a second linear control through a guarded transvection.
theorem pullback (l d a b : Bool) :
    bx l (d && (a && b)) = bx l ((d && a) && b) := by
  cases l <;> cases d <;> cases a <;> cases b <;> decide

-- A fixed common control turns the branch map into a sequence of linear shears.
theorem common_control (c u v : Bool) :
    (c && bx u v) = bx (c && u) (c && v) := by
  cases c <;> cases u <;> cases v <;> decide

def polar (a b c d : Bool) : Bool := bx (a && d) (b && c)
theorem product_polar (a b c d : Bool) :
    bx (bx (bx ((bx a c) && (bx b d)) (a && b)) (c && d)) false =
      polar a b c d := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

-- Three nonzero linear functionals on a two-dimensional output space.
-- Each nonzero product direction contributes to exactly two scalar projections.
def ind (x : Bool) : Nat := if x then 1 else 0
theorem incidence2 (a b : Bool) (h : a = true ∨ b = true) :
    ind a + ind b + ind (bx a b) = 2 := by
  cases a <;> cases b <;> simp [ind, bx, Bool.xor] at h ⊢

-- A scalar linear-form product has alternating polar rank at most two.
-- Counting alone is an obstruction for the fixed original-coordinate product
-- model, not for general nonlinear intermediate-coordinate synthesis.
theorem three_projection_budget (x y z k : Nat)
    (h : x + y + z ≤ 2*k) : (x+y+z+1)/2 ≤ k := by omega

#print axioms pullback
#print axioms common_control
#print axioms product_polar
#print axioms incidence2
#print axioms three_projection_budget
end PaidPolar659
