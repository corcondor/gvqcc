import Std

namespace CoinFlip
def contribution (guard bit value : Bool) : Bool :=
  guard && bit && value

theorem relabelPhase (guard bit value : Bool) :
    Bool.xor (guard && value) (contribution guard bit value) =
      contribution guard (Bool.xor bit guard) value := by
  cases guard <;> cases bit <;> cases value <;> decide

theorem relabelTwice (guard bit : Bool) :
    Bool.xor (Bool.xor bit guard) guard = bit := by
  cases guard <;> cases bit <;> decide

#print axioms relabelPhase
#print axioms relabelTwice
end CoinFlip
