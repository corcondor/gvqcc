import Std
set_option maxRecDepth 8192
namespace ExactDynamicInterval

def add (a b : Bool) : Bool := Bool.xor a b

def dot (is : List Nat) (r x : Nat → Bool) : Bool :=
  match is with
  | [] => false
  | i :: rest => add (r i && x i) (dot rest r x)

theorem xor4 (a b c d : Bool) :
    add (add a b) (add c d) = add (add a c) (add b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem mul_add (a b x : Bool) :
    (add a b && x) = add (a && x) (b && x) := by
  cases a <;> cases b <;> cases x <;> decide

theorem dot_add (is : List Nat) (r s x : Nat → Bool) :
    dot is (fun i => add (r i) (s i)) x =
      add (dot is r x) (dot is s x) := by
  induction is with
  | nil => rfl
  | cons i rest ih =>
    simp only [dot, ih, mul_add]
    exact xor4 _ _ _ _

-- A row operation preserves a pair of affine constraints.
theorem eliminate_equation (a b u v : Bool) :
    ((a == u) && (b == v)) =
      ((add a b == add u v) && (b == v)) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

theorem back_substitute (tail rhs : Bool) :
    add (add rhs tail) tail = rhs := by
  cases tail <;> cases rhs <;> decide

theorem shortened_coordinate (p correction : Bool)
    (h : p = correction) : add p correction = false := by
  subst correction
  cases p <;> decide

def q5 (a b c d e : Bool) : Bool := add (add (add (add a b) c) d) e

theorem proxy_and (a b c d e f m : Bool) :
    (a && b && c && d && q5 a b c d e && f && m) =
    (a && b && c && d && e && f && m) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases f <;> cases m <;> decide

theorem proxy_debt (a b c d e coin : Bool) :
    (coin && q5 a b c d e) =
    q5 (coin && a) (coin && b) (coin && c) (coin && d) (coin && e) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases coin <;> decide

theorem start_erase (a b c d e : Bool) :
    add (add (add (add (add e (q5 a b c d e)) a) b) c) d = false := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> decide

theorem pivot_starter_erase (q : Bool) : add q q = false := by
  cases q <;> decide

theorem replacement_capacity (n : Nat) (h : n = 14) :
    n - 1 + 1 = 14 := by omega

theorem admission_capacity (n : Nat) (h : n < 14) : n + 1 ≤ 14 := by omega

theorem width : 865 + 10 + 14 = (889 : Nat) := by decide

#print axioms dot_add
#print axioms eliminate_equation
#print axioms back_substitute
#print axioms shortened_coordinate
#print axioms proxy_and
#print axioms proxy_debt
#print axioms start_erase
#print axioms pivot_starter_erase
#print axioms replacement_capacity
#print axioms admission_capacity
#print axioms width
end ExactDynamicInterval
