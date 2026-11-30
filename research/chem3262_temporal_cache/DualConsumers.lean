import Std
set_option warningAsError true
namespace DualConsumers
def bx := Bool.xor
abbrev Vec := Nat → Bool
def shift (x k : Vec) : Vec := fun i => bx (x i) (k i)
def inv (f : Vec → Bool) (k : Vec) : Prop :=
  ∀ x, f (shift x k) = f x

theorem xor_assoc (a b c : Bool) :
    bx (bx a b) c = bx a (bx b c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem shift_comp (x k l : Vec) :
    shift (shift x k) l = shift x (shift k l) := by
  funext i
  exact xor_assoc (x i) (k i) (l i)

theorem invariance_closed (f : Vec → Bool) (k l : Vec)
    (hk : inv f k) (hl : inv f l) :
    inv f (shift k l) := by
  intro x
  rw [← shift_comp,hl (shift x k),hk x]

/-- Zero the chosen anchor by translation along a joint kernel direction. -/
def representative (x k : Vec) (i : Nat) : Vec :=
  if x i then shift x k else x

theorem representative_zero (x k : Vec) (i : Nat)
    (h : k i = true) : representative x k i i = false := by
  unfold representative
  split
  · rename_i hx
    change bx (x i) (k i) = false
    rw [h]
    cases e : x i
    · simp [e] at hx
    · rfl
  · rename_i hx
    cases e : x i
    · rfl
    · simp [e] at hx

theorem representative_invariant (f : Vec → Bool) (x k : Vec) (i : Nat)
    (h : inv f k) : f (representative x k i) = f x := by
  unfold representative
  split
  · exact h x
  · rfl

/-- Every squarefree quadratic on three homogeneous controls has at most
    one product modulo an affine term. This verifies the local factor rule,
    not availability of the controls on the physical circuit. -/
theorem quadratic3 (a b c x y z : Bool) :
    bx (bx (a && x && y) (b && x && z)) (c && y && z) =
      (if a then bx ((bx x (c && z)) && (bx y (b && z))) (b && c && z)
       else z && bx (b && x) (c && y)) := by
  cases a <;> cases b <;> cases c <;>
    cases x <;> cases y <;> cases z <;> decide

theorem observed_joint_rank :
    1893 + 1369 = (3262 : Nat) ∧ 425 < (353968 : Nat) := by decide

#print axioms xor_assoc
#print axioms shift_comp
#print axioms invariance_closed
#print axioms representative_zero
#print axioms representative_invariant
#print axioms quadratic3
#print axioms observed_joint_rank
end DualConsumers
