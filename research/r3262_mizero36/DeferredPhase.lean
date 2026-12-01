import Std
namespace DeferredPhase
def xorSum : List Bool → Bool
  | [] => false
  | x :: xs => Bool.xor x (xorSum xs)
theorem distribute (b : Bool) (xs : List Bool) :
    (b && xorSum xs) = xorSum (xs.map (fun x => b && x)) := by
  induction xs with
  | nil => cases b <;> rfl
  | cons x xs ih =>
    simp only [xorSum, List.map_cons, ← ih]
    cases b <;> cases x <;> cases xorSum xs <;> rfl
theorem deferred (phase b f : Bool) (terms : List Bool)
    (h : f = xorSum terms) :
    Bool.xor (Bool.xor phase (b && f)) (xorSum (terms.map (fun x => b && x))) = phase := by
  rw [← distribute, ← h]
  cases phase <;> cases b <;> cases f <;> rfl
theorem zero_guard (x a b : Bool) : Bool.xor x (false && a && b) = x := by
  cases x <;> rfl
theorem joint_guard (b c x y : Bool) :
    ((b && c) && Bool.xor x y) = Bool.xor (b && c && x) (b && c && y) := by
  cases b <;> cases c <;> cases x <;> cases y <;> rfl
theorem patch_cost : (161 : Nat) + 12 + 8 = 181 := by decide
#print axioms distribute
#print axioms deferred
#print axioms zero_guard
#print axioms joint_guard
#print axioms patch_cost
end DeferredPhase
