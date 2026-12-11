import Std
set_option autoImplicit false
namespace PackedDual

theorem residual_order (n k dr : Int) (hr : dr < k) :
    dr - (n + k) < -n := by omega

theorem quotient_order (n k dq : Int) (hq : dq < n-k) :
    dq - n < -k := by omega

theorem common_denominator {R : Type} (add mul : R → R → R)
    (f x y z t q r : R)
    (hf : mul f y = add z (mul x t))
    (hz : z = add (mul y q) r) :
    mul f y = add (add (mul y q) r) (mul x t) := by
  rw [hf, hz]

theorem rank_three_return (p q u v : Bool) :
    Bool.xor (Bool.xor (Bool.xor (Bool.xor p q) u) v)
      (Bool.xor p q) = Bool.xor u v := by
  cases p <;> cases q <;> cases u <;> cases v <;> decide

theorem measured_and_debt (a b m : Bool) :
    Bool.xor (m && (a && b)) (m && a && b) = false := by
  cases a <;> cases b <;> cases m <;> decide

theorem triangular_unique {R : Type} (x y : Nat → R)
    (f : Nat → (Nat → R) → R)
    (hlocal : ∀ k a b, (∀ j, j < k → a j = b j) → f k a = f k b)
    (hx : ∀ k, x k = f k x) (hy : ∀ k, y k = f k y) : ∀ k, x k = y k := by
  have hp : ∀ n k, k < n → x k = y k := by
    intro n
    induction n with
    | zero => intro k hk; omega
    | succ n ih =>
      intro k hk
      by_cases h : k < n
      · exact ih k h
      · have e : k = n := by omega
        subst k
        rw [hx n, hy n]
        exact hlocal n x y (fun j hj => ih j hj)
  intro k
  exact hp (k+1) k (by omega)

theorem live_width : (840 : Nat)+12+12+12+12+1 = 889 := by decide

theorem paid_total : (367952 : Nat)*2+69790*2+4095*11 = 920529 := by decide

theorem phase_saved : (123676 : Nat)*2-69790*2 = 107772 := by decide

#print axioms residual_order
#print axioms quotient_order
#print axioms common_denominator
#print axioms rank_three_return
#print axioms measured_and_debt
#print axioms triangular_unique
#print axioms live_width
#print axioms paid_total
#print axioms phase_saved
end PackedDual
