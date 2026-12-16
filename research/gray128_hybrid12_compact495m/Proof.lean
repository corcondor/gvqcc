import Std

namespace Hybrid12Compact

theorem local_guard_reserve (n z0 z1 e0 e1 : Nat)
    (h0 : z0 ≤ n) (h1 : z1 ≤ n)
    (he0 : e0 ≤ 1) (he1 : e1 ≤ 1) (hg : z0 + 2 ≤ z1) :
    11 * (n - z1) + 11 * e1 + 11 ≤ 11 * (n - z0) + 11 * e0 := by
  omega

theorem local_guard_one_gain (n z0 z1 e0 e1 : Nat)
    (h0 : z0 ≤ n) (h1 : z1 ≤ n)
    (he0 : e0 ≤ 1) (he1 : e1 ≤ 1) (hg : z0 + 1 ≤ z1) :
    11 * (n - z1) + 11 * e1 ≤ 11 * (n - z0) + 11 * e0 := by
  omega

def bit (a : Bool) : Nat := if a then 1 else 0
def sumBit (a b c : Bool) : Bool := Bool.xor (Bool.xor a b) c
def carryBit (a b c : Bool) : Bool := Bool.xor (a && !(Bool.xor a b)) (c && (Bool.xor a b))

theorem carry_save (a b c : Bool) :
    bit (sumBit a b c) + 2 * bit (carryBit a b c) = bit a + bit b + bit c := by
  cases a <;> cases b <;> cases c <;> decide

theorem nonzero_candidate_does_not_overflow (z : Nat) (h : z ≤ 4025) : z + 1 < 4096 := by
  omega

theorem cap_arithmetic : (495793857 : Nat) + 3206143 = 499000000 := by decide

end Hybrid12Compact
#print axioms Hybrid12Compact.local_guard_reserve
#print axioms Hybrid12Compact.local_guard_one_gain
#print axioms Hybrid12Compact.carry_save
#print axioms Hybrid12Compact.nonzero_candidate_does_not_overflow
#print axioms Hybrid12Compact.cap_arithmetic
