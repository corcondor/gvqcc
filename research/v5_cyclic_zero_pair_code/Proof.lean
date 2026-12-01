import Std
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace CyclicPairCode

/-- No adjacent set bits in the circular twelve-bit word. -/
def independent (n : Nat) : Bool :=
  (List.range 12).all (fun i => !(n.testBit i && n.testBit ((i+1)%12)))

def forbidden (e : Nat) : Bool :=
  e != 0 && independent (4095-e)

def checkDelta (d : Nat) : Bool :=
  (List.range 36).all (fun j =>
    (List.range 36).all (fun k => !forbidden ((j + k * 2^d)%4095)))

theorem missing_count :
    ((List.range 4095).filter (fun n => n != 0 && independent n)).length = 321 := by decide
theorem delta1 : checkDelta 1 = true := by decide
theorem delta3 : checkDelta 3 = true := by decide
theorem delta5 : checkDelta 5 = true := by decide
theorem delta7 : checkDelta 7 = true := by decide
theorem delta9 : checkDelta 9 = true := by decide
theorem delta11 : checkDelta 11 = true := by decide

/-- Equal cross coefficients cancel in characteristic two. -/
theorem equal_cross_cancel {F : Type} (add mul : F → F → F) (zero : F)
    (hx : ∀ a, add a a = zero) (hc : ∀ a b, mul a b = mul b a)
    (x y c : F) :
    add (mul (mul x y) c) (mul (mul y x) c) = zero := by
  rw [hc y x, hx]

theorem zero_pair (x y : Bool) : ((!x) && (!y)) = (!(x || y)) := by
  cases x <;> cases y <;> decide

theorem phase_linear (x y w : Bool) :
    ((x ^^ y) && w) = ((x && w) ^^ (y && w)) := by
  cases x <;> cases y <;> cases w <;> decide

theorem erase_debt (p x m : Bool) :
    ((p ^^ (m && x)) ^^ (m && x)) = p := by
  cases p <;> cases x <;> cases m <;> decide

theorem budget : (4095 : Nat) - 321 = 3774 ∧
    321 - 71 = 250 ∧ 4024 - 3774 = 250 ∧
    840 + 50 + 10 = 900 := by decide

#print axioms missing_count
#print axioms delta1
#print axioms delta3
#print axioms delta5
#print axioms delta7
#print axioms delta9
#print axioms delta11
#print axioms equal_cross_cancel
#print axioms zero_pair
#print axioms phase_linear
#print axioms erase_debt
#print axioms budget
end CyclicPairCode
