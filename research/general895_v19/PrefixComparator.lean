import Std
set_option autoImplicit false
namespace General895V19
def bx (x y : Bool) : Bool := Bool.xor x y

theorem dirty_fanout (d f a t : Bool) :
    bx (bx t (d && a)) (bx d f && a) = bx t (f && a) := by
  cases d <;> cases f <;> cases a <;> cases t <;> decide
theorem dirty_restore (d f : Bool) : bx (bx d f) f = d := by
  cases d <;> cases f <;> decide

theorem output_shear (p t h : Bool) :
    (bx p h, bx (bx t p) (bx p h)) = (bx p h, bx t h) := by
  cases p <;> cases t <;> cases h <;> decide

theorem four_output_shear (p a b c h : Bool) :
    (bx (bx a p) (bx p h), bx (bx b p) (bx p h), bx (bx c p) (bx p h)) =
      (bx a h, bx b h, bx c h) := by
  cases p <;> cases a <;> cases b <;> cases c <;> cases h <;> decide

theorem prefix_or (v r : Bool) :
    bx (!v) (v && r) = (!v || r) := by
  cases v <;> cases r <;> decide

def ltStep (v lim lower : Bool) : Bool :=
  if lim then bx (!v) (v && lower) else (!v && lower)

def comparePrefix (v lim : Nat) : Nat → Bool
  | 0 => false
  | n+1 => ltStep (v.testBit n) (lim.testBit n) (comparePrefix v lim n)

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem comparator_exact : ∀ v lim : Fin 64,
    comparePrefix v.val lim.val 6 = decide (v.val < lim.val) := by decide

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem active_comparator_exact : ∀ v lim : Fin 64, ∀ on : Bool,
    (on && comparePrefix v.val lim.val 6) =
      (on && decide (v.val < lim.val)) := by decide

theorem affine_hmr (v r m : Bool) :
    bx (m && bx (!v) (v && r)) (m && !v) = (m && v && r) := by
  cases v <;> cases r <;> cases m <;> decide

theorem joint_phase_repay (m on v : Bool) :
    bx (m && (on && v)) (m && on && v) = false := by
  cases m <;> cases on <;> cases v <;> decide

theorem v18_static : (2911222 : Nat) = 2907626 + 3596 := by decide
theorem v18_matched : (10319445826 : Nat) = 10306914018 + 12531808 := by decide

#print axioms dirty_fanout
#print axioms dirty_restore
#print axioms output_shear
#print axioms four_output_shear
#print axioms prefix_or
#print axioms comparator_exact
#print axioms active_comparator_exact
#print axioms affine_hmr
#print axioms joint_phase_repay
#print axioms v18_static
#print axioms v18_matched
end General895V19
