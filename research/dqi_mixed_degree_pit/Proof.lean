import Std
namespace MixedDegreePIT
-- x=2k counts the non-base roots (conjugate pairs); l counts the base roots.
theorem root_budget_fin :
    ((List.range 33).all (fun a => (List.range 33).all (fun b =>
      if a+b ≤ 32 then decide (a*b ≤ 256) else true))) = true := by decide
-- Bound = (4098/4096)^2 / 2^56 + 1/2^55.
-- Previous #373 = (4098/2^31)^3 + 1/2^54.
theorem better_bound :
    (4098^2 + 2 * 4096^2 : Nat) * 2^13 <
      (4098^3 + 2^39 : Nat) := by decide
def x (a b : Bool) : Bool := Bool.xor a b
theorem hmr_return (a b m : Bool) : x ((a && b) && m) (a && b && m) = false := by
  cases a <;> cases b <;> cases m <;> decide
theorem transpose_debt (a b r s : Bool) :
    x ((a && b) && r) ((a && b) && s) = ((a && b) && x r s) := by
  cases a <;> cases b <;> cases r <;> cases s <;> decide
theorem shear_inverse (a b : Bool) : x (x a b) b = a := by
  cases a <;> cases b <;> decide
theorem delayed_intercept (nu old new k : Bool) :
    x (x (x nu (old && k)) (old && k)) (new && k) = x nu (new && k) := by
  cases nu <;> cases old <;> cases new <;> cases k <;> decide
theorem guard_reserve (old new : Nat) (h : old < new) : old+1 ≤ new := by omega
theorem cost : 2*2*99 + 2*2*42 + 24 + 28 + 1 + 23 = (640 : Nat) := by decide
#print axioms root_budget_fin
#print axioms better_bound
#print axioms hmr_return
#print axioms transpose_debt
#print axioms shear_inverse
#print axioms delayed_intercept
#print axioms guard_reserve
#print axioms cost
end MixedDegreePIT
