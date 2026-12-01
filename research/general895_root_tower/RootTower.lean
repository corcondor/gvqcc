import Lean
set_option autoImplicit false
namespace GeneralRootTower

-- Boolean coefficientwise phase debt on a measured AND.
theorem and_repay (a b m p : Bool) :
    Bool.xor (Bool.xor p (m && a && b)) (m && a && b) = p := by
  cases a <;> cases b <;> cases m <;> cases p <;> decide

theorem linear_repay (a m p : Bool) :
    Bool.xor (Bool.xor p (m && a)) (m && a) = p := by
  cases a <;> cases m <;> cases p <;> decide

def gated {A : Type} (zero : A) (g : Bool) (a : A) : A :=
    if g then a else zero

-- For zero-preserving stages, gating may move upstream across the stage.
theorem move_gate {A B : Type} (za : A) (zb : B) (f : A → B)
    (hz : f za = zb) (g : Bool) (a : A) :
    f (gated za g a) = gated zb g (f a) := by
  cases g <;> simp [gated, hz]

theorem mul_gate {A : Type} (zero : A) (mul : A → A → A)
    (hz : ∀ a, mul a zero = zero) (g : Bool) (a b : A) :
    mul a (gated zero g b) = gated zero g (mul a b) := by
  cases g <;> simp [gated, hz]

-- Norm inversion: the algebraic stage contract is explicit.
theorem tower_gate {A : Type} (z : A) (norm conj inv : A → A)
    (mul : A → A → A) (invzero : inv z = z)
    (mulzero : ∀ a, mul a z = z)
    (g : Bool) (a : A) :
    mul (conj a) (inv (gated z g (norm a))) =
      gated z g (mul (conj a) (inv (norm a))) := by
  rw [move_gate z z inv invzero, mul_gate z mul mulzero]

theorem per_point : (103 : Nat) - (11 + 69) = 23 := by decide
theorem scan_old : (4095 : Nat) * 103 = 421785 := by decide
theorem scan_new : (4095 : Nat) * (11 + 69) = 327600 := by decide
theorem paid_saved : (4095 : Nat) * 23 = 94185 := by decide
theorem full_paid : (3057811 : Nat) - 94185 = 2963626 := by decide
theorem leaf_workspace : (6 : Nat) + 3 + 3 + 3 + 6 + 12 = 33 := by decide
theorem width_fit : (886 : Nat) + 2 ≤ 895 := by decide

#print axioms and_repay
#print axioms linear_repay
#print axioms move_gate
#print axioms mul_gate
#print axioms tower_gate
#print axioms per_point
#print axioms scan_old
#print axioms scan_new
#print axioms paid_saved
#print axioms full_paid
#print axioms leaf_workspace
#print axioms width_fit
end GeneralRootTower
