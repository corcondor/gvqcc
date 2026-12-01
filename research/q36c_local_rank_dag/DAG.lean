import Std
set_option autoImplicit false
namespace LocalRankDAG
def x (a b : Bool) : Bool := Bool.xor a b
def sum : List Bool → Bool
  | [] => false
  | a::as => x a (sum as)
theorem mul_add (a b c : Bool) :
    (a && x b c) = x (a && b) (a && c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem product_pool (a : Bool) (xs : List Bool) :
    (a && sum xs) = sum (xs.map fun z => a && z) := by
  induction xs with
  | nil => cases a <;> rfl
  | cons z zs ih => simp only [sum,List.map_cons,mul_add,ih]
theorem guard_ideal (g a : Bool) (h : g = true) :
    (x g true && a) = false := by
  subst g
  cases a <;> decide
theorem guarded_substitution (g a b : Bool)
    (h : g = true → a = b) : (g && a) = (g && b) := by
  cases g with
  | false => rfl
  | true => exact h rfl
theorem merge_branch (g a b : Bool) :
    x a (g && x a b) = (if g then b else a) := by
  cases g <;> cases a <;> cases b <;> decide
theorem affine_kernel (a b : Bool) (h : b = false) : x a b = a := by
  subst b
  cases a <;> decide
theorem controlled_data (t a b g : Bool) :
    x t (g && a && b) = x t (g && (a && b)) := by
  cases t <;> cases a <;> cases b <;> cases g <;> decide
theorem controlled_phase (t a b c g : Bool) :
    (g && t && x a (b && c)) =
      x (g && t && a) (g && t && b && c) := by
  cases t <;> cases a <;> cases b <;> cases c <;> cases g <;> decide
#print axioms mul_add
#print axioms product_pool
#print axioms guard_ideal
#print axioms guarded_substitution
#print axioms merge_branch
#print axioms affine_kernel
#print axioms controlled_data
#print axioms controlled_phase
end LocalRankDAG
