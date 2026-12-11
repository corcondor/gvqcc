/-! Gate-level Boolean identities for the phase and table kernels. -/

namespace InvSqrt

def carry (a b c : Bool) : Bool := xor a (xor a b && xor a c)

theorem threePhaseTerms (a b c : Bool) :
    a.toNat + b.toNat + c.toNat = (xor (xor a b) c).toNat + 2 * (carry a b c).toNat := by
  cases a <;> cases b <;> cases c <;> decide

/-- X-basis measurement and the conditioned CZ contribute the same sign. -/
theorem eraseCarrySign (a b c measured : Bool) :
    xor (measured && xor (carry a b c) a) (measured && (xor a b && xor a c)) = false := by
  cases a <;> cases b <;> cases c <;> cases measured <;> decide

theorem lookupLastBit (enabled address first second target : Bool) :
    xor (xor target (enabled && first)) ((enabled && address) && xor first second)
      = xor target (enabled && (if address then second else first)) := by
  cases enabled <;> cases address <;> cases first <;> cases second <;> cases target <;> decide

theorem dirtyControl (a b c dirty : Bool) :
    xor ((xor dirty (a && b)) && c) (dirty && c) = (a && b && c) := by
  cases a <;> cases b <;> cases c <;> cases dirty <;> decide

end InvSqrt
