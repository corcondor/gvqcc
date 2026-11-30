import Std
set_option warningAsError true
namespace MultiAnchor

def bx := Bool.xor

theorem xor_cancel (x y : Bool) : bx (bx x y) y = x := by
  cases x <;> cases y <;> decide

theorem xor_shuffle (a b c d : Bool) :
    bx (bx a b) (bx c d) = bx (bx a c) (bx b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem factor_distrib (a b c : Bool) :
    bx (a && b) (a && c) = (a && bx b c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem three_factor_distrib (a b c d : Bool) :
    bx (bx (a && b) (a && c)) (a && d) = (a && bx (bx b c) d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

abbrev Vec := Nat → Bool
def add (x y : Vec) : Vec := fun i => bx (x i) (y i)
def zero : Vec := fun _ => false
def prod (x y : Vec) : Vec := fun i => x i && y i

theorem add_self (x : Vec) : add x x = zero := by
  funext i
  change bx (x i) (x i) = false
  cases x i <;> decide

theorem same_coset_iff (L : Vec → Vec)
    (lin : ∀ x y, L (add x y) = add (L x) (L y)) (x y : Vec) :
    L (add x y) = zero ↔ L x = L y := by
  rw [lin]
  constructor
  · intro h
    funext i
    have hh := congrFun h i
    change bx (L x i) (L y i) = false at hh
    cases hx : L x i <;> cases hy : L y i <;> simp_all [bx]
  · intro h
    rw [h,add_self]

/-- If two historical increments belong to the same coset modulo V+fV,
    their difference can be absorbed by one new factor with affine offset.
    The identity does not assert that the relevant V is live after deletion. -/
theorem pair_factor_absorb (f b u v p q : Bool)
    (h : bx p q = bx (f && u) v) :
    bx (bx (f && b) p) q = bx (f && bx b u) v := by
  cases f <;> cases b <;> cases u <;> cases v <;>
    cases p <;> cases q <;> simp_all [bx]

theorem alternate_factor (a b : Bool) :
    (a && b) = bx (a && bx a b) a := by
  cases a <;> cases b <;> decide

theorem coset_sum (a b c d f : Bool) :
    bx (bx a (f && b)) (bx c (f && d)) =
      bx (bx a c) (f && bx b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases f <;> decide

theorem two_anchor_zero (p q : Bool) :
    bx p p = false ∧ bx q q = false := by
  cases p <;> cases q <;> decide

/-- The two translation directions preserve a consumer if both are
    invariant separately, including the quadratic HMR phase consumer. -/
theorem joint_shift (F : Vec → Bool) (u v : Vec)
    (hu : ∀ x, F (add x u) = F x) (hv : ∀ x, F (add x v) = F x)
    (x : Vec) (p q : Bool) :
    F (add (add x (if p then u else zero)) (if q then v else zero)) = F x := by
  have hz (y : Vec) : add y zero = y := by
    funext i
    change bx (y i) false = y i
    cases y i <;> decide
  cases p <;> cases q <;> simp [hz, hu, hv]

theorem pair_choice (a b c d x y : Bool) :
    bx (bx a (x && c)) (y && d) = bx (bx a (y && d)) (x && c) ∧
    bx (bx b (x && c)) (y && d) = bx (bx b (y && d)) (x && c) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases x <;> cases y <;> decide

theorem counts :
    3262 - 2 = (3260 : Nat) ∧
    9786 = (3*3262 : Nat) ∧ 1061904 = (3*353968 : Nat) := by decide

#print axioms xor_cancel
#print axioms xor_shuffle
#print axioms factor_distrib
#print axioms three_factor_distrib
#print axioms add_self
#print axioms same_coset_iff
#print axioms pair_factor_absorb
#print axioms alternate_factor
#print axioms coset_sum
#print axioms two_anchor_zero
#print axioms joint_shift
#print axioms pair_choice
#print axioms counts
end MultiAnchor
