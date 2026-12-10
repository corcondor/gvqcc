import Std

namespace NestedCarry

-- Each higher digit reads the carry formed from the original lower digits.
def carryDigits (carry : Bool) : List Bool → List Bool
  | [] => []
  | bit :: higher => (bit ^^ carry) :: carryDigits (carry && bit) higher

def value : List Bool → Nat
  | [] => 0
  | bit :: higher => bit.toNat + 2 * value higher

theorem increment_correct (digits : List Bool) (enable : Bool) :
    value (carryDigits enable digits) = (value digits + enable.toNat) % 2 ^ digits.length := by
  induction digits generalizing enable with
  | nil => cases enable <;> decide
  | cons bit higher ih =>
    have mod_append (high low : Nat) (bound : low < 2) :
        low + 2 * (high % 2 ^ higher.length) = (low + 2 * high) % (2 ^ (higher.length + 1)) := by
      have pos : 0 < 2 ^ higher.length := Nat.pow_pos (by decide)
      have remLt := Nat.mod_lt high pos
      have decomp := Nat.mod_add_div high (2 ^ higher.length)
      rw [Nat.pow_succ, Nat.mul_comm (2 ^ higher.length) 2]
      have reduced : low + 2 * (high % 2 ^ higher.length) < 2 * 2 ^ higher.length := by omega
      have split : low + 2 * (high % 2 ^ higher.length + 2 ^ higher.length * (high / 2 ^ higher.length)) =
          low + 2 * (high % 2 ^ higher.length) + (2 * 2 ^ higher.length) * (high / 2 ^ higher.length) := by
        rw [Nat.mul_add, Nat.mul_assoc, Nat.add_assoc]
      symm
      calc
        _ = (low + 2 * (high % 2 ^ higher.length + 2 ^ higher.length * (high / 2 ^ higher.length))) %
            (2 * 2 ^ higher.length) := congrArg (fun x => (low + 2*x) % (2 * 2 ^ higher.length)) decomp.symm
        _ = low + 2 * (high % 2 ^ higher.length) := by
          rw [split, Nat.mul_comm (2 * 2 ^ higher.length), Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt reduced]
    cases bit <;> cases enable <;> simp only [carryDigits, value, ih, Bool.xor, Bool.and, Bool.toNat, List.length_cons]
    · simpa using mod_append (value higher) 0 (by decide)
    · simpa [Nat.add_comm] using mod_append (value higher) 1 (by decide)
    · simpa using mod_append (value higher) 1 (by decide)
    · have twice : 2 * (value higher + 1) = 1 + 2 * value higher + 1 := by omega
      simpa [twice] using mod_append (value higher + 1) 0 (by decide)

theorem exclusive_choice (second_from_first third_from_best : Bool) :
    !((second_from_first && !third_from_best) && third_from_best) = true := by
  cases third_from_best <;> simp

#print axioms increment_correct
#print axioms exclusive_choice

end NestedCarry
