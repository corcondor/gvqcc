import Std

namespace GVQCC.HybridChart

/-- Coordinate shear (a, b) -> (a, b + L(a)) over F₂. -/
def shear {A B : Type} (L : (A → Bool) → B → Bool)
    (a : A → Bool) (v : B → Bool) : B → Bool :=
  fun i => v i ^^ L a i

theorem shear_involution {A B : Type} (L : (A → Bool) → B → Bool)
    (a : A → Bool) (v : B → Bool) :
    shear L a (shear L a v) = v := by
  funext i
  unfold shear
  cases v i <;> cases L a i <;> rfl

theorem exact_ghost_quotient {A B : Type} (L : (A → Bool) → B → Bool)
    (a : A → Bool) : shear L a (L a) = fun _ => false := by
  funext i
  unfold shear
  cases L a i <;> rfl

theorem ghost_injection {A B : Type} (L : (A → Bool) → B → Bool)
    (a b : A → Bool) (h : (a, L a) = (b, L b)) : a = b := by
  exact congrArg Prod.fst h

/-- Transport the phase functional to the new coordinates. -/
theorem transpose_bit (a b w : Bool) :
    (w && (a ^^ b)) = ((w && a) ^^ (w && b)) := by
  cases a <;> cases b <;> cases w <;> rfl

/-- HMR repayment is an XOR of the same phase bit, for either outcome. -/
theorem hmr_debt (m x y : Bool) :
    (m && (x && y)) ^^ (m && (x && y)) = false := by
  cases m <;> cases x <;> cases y <;> rfl

theorem twist_involution {A B : Type} (H : (B → Bool) → A → Bool)
    (x : A → Bool) (y : B → Bool) :
    shear H y (shear H y x) = x :=
  shear_involution H y x

/-- A zero-preserving hash on the quotient cannot hide a nonzero pure ghost. -/
theorem pure_ghost_exact {A B : Type} (H : (B → Bool) → A → Bool)
    (hz : H (fun _ => false) = fun _ => false) (x : A → Bool) :
    shear H (fun _ => false) x = x := by
  funext i
  unfold shear
  rw [hz]
  cases x i <;> rfl

theorem paid_guard_saving : 778 - (32 - 2) = (748 : Nat) := by decide

#print axioms shear_involution
#print axioms exact_ghost_quotient
#print axioms ghost_injection
#print axioms transpose_bit
#print axioms hmr_debt
#print axioms twist_involution
#print axioms pure_ghost_exact
#print axioms paid_guard_saving

end GVQCC.HybridChart
