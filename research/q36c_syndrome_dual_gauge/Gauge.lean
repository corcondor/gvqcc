import Std
namespace SyndromeDualGauge
def dot : List (Bool × Bool) → Bool
  | [] => false
  | (a,b)::xs => Bool.xor (a && b) (dot xs)
theorem dot_single (a b c : Bool) :
    (a && Bool.xor b c) = Bool.xor (a && b) (a && c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem parity4 (a b c d : Bool) :
    Bool.xor (Bool.xor a b) (Bool.xor c d) =
      Bool.xor (Bool.xor a c) (Bool.xor b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem restore_mask (a b : Bool) : Bool.xor (Bool.xor a b) b = a := by
  cases a <;> cases b <;> decide
theorem phase_repay (a b : Bool) : Bool.xor (Bool.xor a b) b = a := restore_mask a b
#print axioms dot_single
#print axioms parity4
#print axioms restore_mask
#print axioms phase_repay
end SyndromeDualGauge
