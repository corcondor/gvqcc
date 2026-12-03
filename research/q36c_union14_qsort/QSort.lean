import Std
set_option autoImplicit false
namespace QSort
def x (a b : Bool) : Bool := Bool.xor a b
def step (f a b : Bool) : Bool := x (f && !(x a b)) b
def run : List (Bool × Bool) → Bool → Bool
  | [], f => f
  | p :: ps, f => run ps (step f p.1 p.2)
def equal : List (Bool × Bool) → Bool
  | [] => true
  | p :: ps => !(x p.1 p.2) && equal ps
theorem step_delta (f g a b : Bool) :
    x (step f a b) (step g a b) = (x f g && !(x a b)) := by
  cases f <;> cases g <;> cases a <;> cases b <;> decide
theorem and_assoc (a b c : Bool) : ((a && b) && c) = (a && (b && c)) := by
  cases a <;> cases b <;> cases c <;> decide
theorem run_delta (ps : List (Bool × Bool)) (f g : Bool) :
    x (run ps f) (run ps g) = (x f g && equal ps) := by
  induction ps generalizing f g with
  | nil => cases f <;> cases g <;> decide
  | cons p ps ih =>
    simp only [run, equal]
    rw [ih, step_delta, and_assoc]
def exchange {A : Type} (f : Bool) (a b : A) : A × A :=
  if f then (b, a) else (a, b)
theorem tied_keys {A K : Type} (key : A → K) (f : Bool) (a b : A)
    (h : key a = key b) :
    (key (exchange f a b).1, key (exchange f a b).2) = (key a, key b) := by
  cases f <;> simp [exchange, h]
theorem symmetric_consumer {A B : Type} (F : A → A → B)
    (h : ∀ a b, F a b = F b a) (f : Bool) (a b : A) :
    F (exchange f a b).1 (exchange f a b).2 = F a b := by
  cases f
  · rfl
  · exact h b a
theorem op_reduction : (1072772507 - 1018597807 : Nat) = 54174700 := by decide
theorem bit_reduction : (378298 - 375167 : Nat) = 3131 := by decide
#print axioms step_delta
#print axioms run_delta
#print axioms tied_keys
#print axioms symmetric_consumer
#print axioms op_reduction
#print axioms bit_reduction
end QSort
