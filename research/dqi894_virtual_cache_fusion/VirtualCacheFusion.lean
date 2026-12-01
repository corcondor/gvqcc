import Std
set_option warningAsError true
namespace VirtualCacheFusion

def addMask (s t : Nat → Bool) : Nat → Bool := fun i => s i != t i

theorem add_commute (s a b : Nat → Bool) :
    addMask (addMask s a) b = addMask (addMask s b) a := by
  funext i
  unfold addMask
  cases s i <;> cases a i <;> cases b i <;> rfl

theorem same_target_scale {F : Type} (mul : F → F → F)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (comm : ∀ a b, mul a b = mul b a) (x a b : F) :
    mul (mul x a) b = mul (mul x b) a := by
  rw [assoc, comm a b, ← assoc]

def run {S : Type} (s : S) (ops : List (S → S)) : S :=
  ops.foldl (fun t f => f t) s

theorem adjacent_commute {S : Type} (s : S) (f g : S → S)
    (h : ∀ x, g (f x) = f (g x)) (tail : List (S → S)) :
    run s (f :: g :: tail) = run s (g :: f :: tail) := by
  change run (g (f s)) tail = run (f (g s)) tail
  rw [h]

theorem cache_count : 71 - 70 = (1 : Nat) := by decide
theorem per_direction : 78758 - 64 = (78694 : Nat) := by decide
theorem full_delta : 2 * (78758 - 78694) = (128 : Nat) := by decide
theorem p34 : 223757 - 128 = (223629 : Nat) := by decide
theorem p33 : 228141 - 128 = (228013 : Nat) := by decide
theorem p30 : 243369 - 128 = (243241 : Nat) := by decide
theorem p26 : 274413 - 128 = (274285 : Nat) := by decide

#print axioms add_commute
#print axioms same_target_scale
#print axioms adjacent_commute
#print axioms cache_count
#print axioms per_direction
#print axioms full_delta
#print axioms p34
#print axioms p33
#print axioms p30
#print axioms p26
end VirtualCacheFusion
