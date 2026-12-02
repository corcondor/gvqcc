import Std
set_option autoImplicit false
namespace GreenContinuant

variable {R : Type}

theorem rearrange (mul : R → R → R)
    (ma : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (mc : ∀ a b, mul a b = mul b a)
    (l w c p : R) :
    mul (mul l w) (mul c p) = mul (mul l c) (mul w p) := by
  calc
    _ = mul l (mul w (mul c p)) := ma l w (mul c p)
    _ = mul l (mul (mul w c) p) := by rw [ma w c p]
    _ = mul l (mul (mul c w) p) := by rw [mc w c]
    _ = mul l (mul c (mul w p)) := by rw [ma c w p]
    _ = mul (mul l c) (mul w p) := (ma l c (mul w p)).symm

-- The two equations for a normalized aligned pair, over an arbitrary
-- commutative semiring (laws supplied explicitly).
theorem pair_low (add mul : R → R → R)
    (ma : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (mc : ∀ a b, mul a b = mul b a)
    (a w c p q : R) :
    add (mul a (mul c p)) (mul w q) =
    add (mul (mul c a) p) (mul w q) := by
  rw [← ma a c p, mc a c]

theorem pair_high (add mul : R → R → R)
    (ac : ∀ a b, add a b = add b a)
    (ma : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (mc : ∀ a b, mul a b = mul b a)
    (ld : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (beta l w c p e : R) :
    add (mul (mul beta (mul l c)) e) (mul (mul l w) (mul c p)) =
    mul (mul l c) (add (mul w p) (mul beta e)) := by
  calc
    _ = add (mul (mul l c) (mul beta e)) (mul (mul l w) (mul c p)) := by
      rw [mc beta (mul l c), ma (mul l c) beta e]
    _ = add (mul (mul l c) (mul beta e)) (mul (mul l c) (mul w p)) := by
      rw [rearrange mul ma mc l w c p]
    _ = add (mul (mul l c) (mul w p)) (mul (mul l c) (mul beta e)) := ac _ _
    _ = mul (mul l c) (add (mul w p) (mul beta e)) := (ld _ _ _).symm

def x (a b : Bool) : Bool := Bool.xor a b
def a (u v : Bool) : Bool := Bool.and u v
theorem mask_distrib (m u v : Bool) :
    a m (x u v) = x (a m u) (a m v) := by
  cases m <;> cases u <;> cases v <;> decide
theorem row_difference (sigNext beta v : Bool) :
    x (a (x sigNext beta) v) (a sigNext v) = a beta v := by
  cases sigNext <;> cases beta <;> cases v <;> decide

theorem ten_stage_arithmetic : (295 - (115 + 130) : Nat) * 42 = 2100 := by decide
theorem eight_stage_arithmetic : (244 - (75 + 130) : Nat) * 42 = 1638 := by decide
theorem ten_stage_break_even : (295 - (115 + 130) : Nat) = 50 := by decide

#print axioms rearrange
#print axioms pair_low
#print axioms pair_high
#print axioms mask_distrib
#print axioms row_difference
#print axioms ten_stage_arithmetic
#print axioms eight_stage_arithmetic
#print axioms ten_stage_break_even
end GreenContinuant
