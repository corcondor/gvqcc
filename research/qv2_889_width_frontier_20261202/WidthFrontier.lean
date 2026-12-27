import Std

/- Local Boolean laws, not a proof of the full 889Q tape or its compiler. -/
def bx (a b : Bool) : Bool := Bool.xor a b

theorem guardParity (a b t g h : Bool) :
    bx (bx t (a && b && g)) (a && b && h) =
    bx t (a && b && bx g h) := by
  cases a <;> cases b <;> cases t <;> cases g <;> cases h <;> decide

theorem targetFanout (a b x y : Bool) :
    (bx x (a && b), bx (bx y x) (bx x (a && b))) =
    (bx x (a && b), bx y (a && b)) := by
  cases a <;> cases b <;> cases x <;> cases y <;> decide

theorem xorDelay (t p u : Bool) :
    bx (bx t p) u = bx (bx t u) p := by
  cases t <;> cases p <;> cases u <;> decide

theorem sharedProduct (a b c : Bool) :
    bx (a && b) (a && c) = (a && bx b c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem phaseDebt (a b t m : Bool) :
    bx (m && bx t (a && b)) (m && t) = (m && a && b) := by
  cases a <;> cases b <;> cases t <;> cases m <;> decide

theorem normRetentionDoesNotFit : ¬ (877 + 18 ≤ (889 : Nat)) := by decide
theorem originalScratchFits : 877 + 12 = (889 : Nat) := by decide
#print axioms guardParity
#print axioms targetFanout
#print axioms xorDelay
#print axioms sharedProduct
#print axioms phaseDebt
#print axioms normRetentionDoesNotFit
#print axioms originalScratchFits
