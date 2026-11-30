import Std
namespace V6Zero
inductive A where
  | z | o | u
  deriving DecidableEq, Repr
def admits : A → Bool → Bool
  | .z, b => !b
  | .o, b => b
  | .u, _ => true
def join (a b : A) : A := if a = b then a else .u
def axor : A → A → A
  | .z, .z | .o, .o => .z
  | .z, .o | .o, .z => .o
  | _, _ => .u
def aand : A → A → A
  | .z, _ | _, .z => .z
  | .o, .o => .o
  | _, _ => .u
def neg : A → A
  | .z => .o
  | .o => .z
  | .u => .u
theorem xor_sound (a b : A) (x y : Bool) :
    admits a x = true → admits b y = true →
    admits (axor a b) (Bool.xor x y) = true := by
  cases a <;> cases b <;> cases x <;> cases y <;> decide
theorem and_sound (a b : A) (x y : Bool) :
    admits a x = true → admits b y = true →
    admits (aand a b) (x && y) = true := by
  cases a <;> cases b <;> cases x <;> cases y <;> decide
theorem neg_sound (a : A) (x : Bool) :
    admits a x = true → admits (neg a) (!x) = true := by
  cases a <;> cases x <;> decide
theorem scope_join (a b : A) (x y g : Bool) :
    admits a x = true → admits b y = true →
    admits (join a b) (if g then y else x) = true := by
  cases a <;> cases b <;> cases x <;> cases y <;> cases g <;> decide
theorem ccx_shadow (a b t : A) (x y v : Bool) :
    admits a x = true → admits b y = true → admits t v = true →
    admits (axor t (aand a b)) (Bool.xor v (x && y)) = true := by
  cases a <;> cases b <;> cases t <;> cases x <;> cases y <;> cases v <;> decide
theorem phase_zero (p : Bool) : Bool.xor p (p && true) = false := by
  cases p <;> decide
theorem phase_nonzero (p q : Bool) : Bool.xor p (q && false) = p := by
  cases p <;> cases q <;> decide
theorem hmr_and_repay (a b m : Bool) :
    Bool.xor (m && (a && b)) ((m && a) && b) = false := by
  cases a <;> cases b <;> cases m <;> decide
theorem twist_involution (x h : Bool) : Bool.xor (Bool.xor x h) h = x := by
  cases x <;> cases h <;> decide
end V6Zero
#print axioms V6Zero.xor_sound
#print axioms V6Zero.and_sound
#print axioms V6Zero.neg_sound
#print axioms V6Zero.scope_join
#print axioms V6Zero.ccx_shadow
#print axioms V6Zero.phase_zero
#print axioms V6Zero.phase_nonzero
#print axioms V6Zero.hmr_and_repay
#print axioms V6Zero.twist_involution
