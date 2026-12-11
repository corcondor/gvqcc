/- Local division and Karatsuba identities used in the 900Q arithmetic. -/

theorem halfBezoutAtRoot {K : Type} (add mul : K → K → K)
    (mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (add_mul : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c))
    (a b root u v one : K) (atRoot : a = mul root b)
    (bezout : add (mul u a) (mul v b) = one) :
    mul (add (mul u root) v) b = one := by
  rw [add_mul, mul_assoc, ← atRoot]
  exact bezout

theorem karatsubaMiddleBit (a₀ a₁ b₀ b₁ : Bool) :
    Bool.xor (Bool.xor (a₀ && b₀) (a₁ && b₁))
      (Bool.xor a₀ a₁ && Bool.xor b₀ b₁) = Bool.xor (a₀ && b₁) (a₁ && b₀) := by
  cases a₀ <;> cases a₁ <;> cases b₀ <;> cases b₁ <;> rfl

#print axioms halfBezoutAtRoot
#print axioms karatsubaMiddleBit
