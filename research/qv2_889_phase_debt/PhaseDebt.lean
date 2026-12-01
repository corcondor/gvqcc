import Lean

namespace QV2PhaseDebt
def bx (a b : Bool) : Bool := Bool.xor a b

-- The measured line starts at zero, so its value after the CCX is a*b.
-- The paired CX restores t; measurement phase and coin-controlled CZ cancel.
def old (a b t s c m : Bool) : Bool × Bool × Bool :=
  let p := a && b
  let tmp := bx t p
  let phase := bx (bx (c && tmp) (c && s)) (bx (m && p) (m && p))
  (bx tmp p, false, phase)

def new (a b t s c : Bool) : Bool × Bool × Bool :=
  (t, false, bx (bx (c && t) (c && (a && b))) (c && s))

theorem phase_debt_transport (a b t s c m : Bool) :
    old a b t s c m = new a b t s c := by
  cases a <;> cases b <;> cases t <;> cases s <;> cases c <;> cases m <;> decide

theorem xor_transport (t p c : Bool) :
    (c && bx t p) = bx (c && t) (c && p) := by
  cases t <;> cases p <;> cases c <;> decide

theorem dead_zero_measurement (m : Bool) : (m && false) = false := by
  cases m <;> decide

theorem cancellation (m p : Bool) : bx (m && p) (m && p) = false := by
  cases m <;> cases p <;> decide

#print axioms phase_debt_transport
#print axioms xor_transport
#print axioms dead_zero_measurement
#print axioms cancellation
end QV2PhaseDebt
