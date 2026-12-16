import Std
set_option autoImplicit false
namespace Q36cRelocation

def bx (a b : Bool) : Bool := Bool.xor a b
def aff4 (k a b c d : Bool) : Bool := bx (bx (bx (bx k a) b) c) d
def correction (m k a b c d : Bool) : Bool :=
  aff4 (m && k) (m && a) (m && b) (m && c) (m && d)

theorem distribute (m k a b c d : Bool) :
    correction m k a b c d = (m && aff4 k a b c d) := by
  cases m <;> cases k <;> cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem delayed_repayment (m v k a b c d : Bool)
    (h : v = aff4 k a b c d) :
    bx (m && v) (correction m k a b c d) = false := by
  subst v
  cases m <;> cases k <;> cases a <;> cases b <;> cases c <;> cases d <;> decide

-- This theorem explicitly needs the old correction to be state-neutral and phase-correct.
-- It does NOT establish these hypotheses on the actual 132M-operation circuit.
theorem paired_phase_state {S : Type} (oldState newState : S)
    (basePhase oldDebt newDebt : Bool)
    (stateEq : oldState = newState) (debtEq : oldDebt = newDebt) :
    (oldState, bx basePhase oldDebt) = (newState, bx basePhase newDebt) := by
  rw [stateEq, debtEq]

-- Both wrong does not imply equal: direct phase mismatch must be checked even
-- on a shot whose value register already fails.
theorem failure_mask_counterexample :
    (true || false) = (true || true) ∧ bx false true = true := by decide

-- Half-paid estimate only for 421 unconditional paid operations in the
-- selected uniform HMR branch, no further guards or altered operations.
theorem conditional_paid_numerator : (0 : Nat) + 421 = 421 := by decide

#print axioms distribute
#print axioms delayed_repayment
#print axioms paired_phase_state
#print axioms failure_mask_counterexample
#print axioms conditional_paid_numerator
end Q36cRelocation
