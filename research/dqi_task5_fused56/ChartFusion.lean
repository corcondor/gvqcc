import Std

namespace GVQCC.ChartFusion

def shear {A B : Type} (L : (A → Bool) → B → Bool)
    (a : A → Bool) (b : B → Bool) : B → Bool :=
  fun i => b i ^^ L a i

theorem shear_twice {A B : Type} (L : (A → Bool) → B → Bool)
    (a : A → Bool) (b : B → Bool) :
    shear L a (shear L a b) = b := by
  funext i
  unfold shear
  cases b i <;> cases L a i <;> rfl

theorem chart_pure_ghost {A B : Type} (L : (A → Bool) → B → Bool)
    (a : A → Bool) : shear L a (L a) = fun _ => false := by
  funext i
  unfold shear
  cases L a i <;> rfl

theorem pure_ghost_guard {A B : Type} (H : (B → Bool) → A → Bool)
    (hz : H (fun _ => false) = fun _ => false) (a : A → Bool) :
    shear H (fun _ => false) a = a := by
  funext i
  unfold shear
  rw [hz]
  cases a i <;> rfl

theorem phase_repay (m a b : Bool) :
    (m && (a && b)) ^^ (m && (a && b)) = false := by
  cases m <;> cases a <;> cases b <;> rfl

theorem guard_cost : 317994 - 18 + (56 - 2) = (318030 : Nat) := by decide

#print axioms shear_twice
#print axioms chart_pure_ghost
#print axioms pure_ghost_guard
#print axioms phase_repay
#print axioms guard_cost
end GVQCC.ChartFusion
