import Std

namespace GuardReserve

def cost (n support extra : Nat) : Nat := 11 * (n - support + extra)

/-- A count gain pays for every uncounted equal-cost predicate. -/
theorem nonincrease (n old new e0 e1 k : Nat)
    (hg : old + k ≤ new) (hn : new ≤ n)
    (_h0 : e0 ≤ k) (h1 : e1 ≤ k) :
    cost n new e1 ≤ cost n old e0 := by
  unfold cost
  omega

theorem strictSaving (n old new e0 e1 k : Nat)
    (hg : old + k + 1 ≤ new) (hn : new ≤ n)
    (_h0 : e0 ≤ k) (h1 : e1 ≤ k) :
    cost n new e1 + 11 ≤ cost n old e0 := by
  unfold cost
  omega

/-- The 4024 actual affine rows leave at most two 11-paid predicates. -/
theorem physicalRows (old new e0 e1 : Nat)
    (hg : old + 2 ≤ new) (hn : new ≤ 4024)
    (h0 : e0 ≤ 2) (h1 : e1 ≤ 2) :
    cost 4024 new e1 ≤ cost 4024 old e0 := by
  exact nonincrease 4024 old new e0 e1 2 hg hn h0 h1

/-- A linear shear and its inverse restore a borrowed coordinate. -/
theorem shearRestore (x t : Bool) :
    Bool.xor (Bool.xor x t) t = x := by
  cases x <;> cases t <;> rfl

/-- Dual phase transport through (x,y) -> (x XOR y,y). -/
theorem shearAdjoint (x y a b : Bool) :
    Bool.xor (a && Bool.xor x y) (b && y) =
    Bool.xor (a && x) (Bool.xor a b && y) := by
  cases x <;> cases y <;> cases a <;> cases b <;> rfl

/-- If both observer families identify two states, their sum does too. -/
theorem observerSum {A : Type} (data phase : A → Bool) (x y : A)
    (hd : data x = data y) (hp : phase x = phase y) :
    Bool.xor (data x) (phase x) = Bool.xor (data y) (phase y) := by
  rw [hd, hp]

#print axioms nonincrease
#print axioms strictSaving
#print axioms physicalRows
#print axioms shearRestore
#print axioms shearAdjoint
#print axioms observerSum

end GuardReserve
