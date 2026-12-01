import Std
set_option autoImplicit false
namespace RestrictedSupport

def bit (b : Bool) : Nat := if b then 1 else 0
def dist (a b : Bool) : Nat := bit (Bool.xor a b)
def crossings (x : Bool × Bool × Bool) : Nat :=
  dist x.1 x.2.1 + dist x.1 x.2.2 + dist x.2.1 x.2.2

theorem column_triangle (a b c : Bool) :
    crossings (a,b,c) ≤ 2 := by
  cases a <;> cases b <;> cases c <;> decide

def total : List (Bool × Bool × Bool) → Nat
  | [] => 0
  | x :: xs => crossings x + total xs

theorem triangle_capacity (xs : List (Bool × Bool × Bool)) :
    total xs ≤ 2 * xs.length := by
  induction xs with
  | nil => decide
  | cons x xs ih =>
    rcases x with ⟨a,b,c⟩
    have hx := column_triangle a b c
    simp only [total, List.length_cons]
    omega

theorem min26 (xs : List (Bool × Bool × Bool)) (h : 16 + 18 + 18 ≤ total xs) :
    26 ≤ xs.length := by
  have hc := triangle_capacity xs
  omega

def ins (v : Nat) : List Nat → List Nat
  | [] => [v]
  | a :: as => if v > a then v :: a :: as else a :: ins v as

def addBasis (b : List Nat) (v : Nat) : List Nat :=
  let r := b.foldl (fun n x => min n (Nat.xor n x)) v
  if r = 0 then b else ins r b

def rankCheck (xs : List Nat) : Nat :=
  (xs.foldl addBasis []).length

theorem rank_0_256 :
    rankCheck [5,15,5,276,551,1088,2176,272,544,1093,2181,266244,532487,331781,663557,69636,139271,278528,557056] = 16 := by decide

theorem rank_0_512 :
    rankCheck [344389,344385,1,2,1040,2080,80,160,320,640,1284,2568,1032513,12,332101,385353,262465,508225,16705,999745,4] = 18 := by decide

theorem rank_256_512 :
    rankCheck [86100,86101,1285,2570,1040,2080,80,160,321,642,258143,3,266324,774231,65616,127071,4181,249941,1] = 18 := by decide

theorem shared_shear_inverse (v s l : Bool) :
    Bool.xor (Bool.xor v (s && l)) (s && l) = v := by
  cases v <;> cases s <;> cases l <;> rfl

theorem affine_shear_change (v s l r : Bool) :
    Bool.xor (Bool.xor v (s && l)) r =
      Bool.xor (Bool.xor v r) (s && l) := by
  cases v <;> cases s <;> cases l <;> cases r <;> rfl

theorem two_gate_budget (n : Nat) (h : 26 ≤ n) :
    28 - n ≤ 2 := by omega

#print axioms column_triangle
#print axioms triangle_capacity
#print axioms min26
#print axioms rank_0_256
#print axioms rank_0_512
#print axioms rank_256_512
#print axioms shared_shear_inverse
#print axioms affine_shear_change
#print axioms two_gate_budget
end RestrictedSupport
