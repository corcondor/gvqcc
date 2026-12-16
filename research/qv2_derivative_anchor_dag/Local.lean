import Std
set_option maxRecDepth 8192
namespace DerivativeAnchor
def add (a b : Bool) : Bool := Bool.xor a b
def q5 (a b c d e : Bool) : Bool := add (add (add (add a b) c) d) e
def half (linear : Bool) : Bool := !linear
theorem xor4 (a b c d : Bool) :
    add (add a b) (add c d) = add (add a c) (add b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem mul_add (a b c : Bool) :
    (add a b && c) = add (a && c) (b && c) := by
  cases a <;> cases b <;> cases c <;> decide
-- Characteristic-two half-space indicators add with one constant correction.
theorem half_add (a b : Bool) :
    half (add a b) = add (add (half a) (half b)) true := by
  cases a <;> cases b <;> decide
def dot (xs : List Nat) (f g : Nat → Bool) : Bool :=
  match xs with
  | [] => false
  | x :: rest => add (f x && g x) (dot rest f g)
theorem dot_add (xs : List Nat) (f g h : Nat → Bool) :
    dot xs (fun x => add (f x) (g x)) h = add (dot xs f h) (dot xs g h) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [dot, ih, mul_add]
    exact xor4 _ _ _ _
theorem halfspace_linear (xs : List Nat) (f g q : Nat → Bool)
    (hz : dot xs (fun _ => true) q = false) :
    dot xs (fun x => half (add (f x) (g x))) q =
      add (dot xs (fun x => half (f x)) q) (dot xs (fun x => half (g x)) q) := by
  simp only [half_add, dot_add, hz]
  cases dot xs (fun x => half (f x)) q <;>
    cases dot xs (fun x => half (g x)) q <;> decide
theorem anchor_reuse (h a b : Bool) (ha : a = h) (hb : b = h) :
    add a b = false := by
  subst a
  subst b
  cases h <;> decide
theorem anchor_terminal (h s : Bool) (hs : s = h) : add h s = false := by
  subst s
  cases h <;> decide
theorem proxy_and (a b c d e f m : Bool) :
    (a && b && c && d && q5 a b c d e && f && m) =
    (a && b && c && d && e && f && m) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases f <;> cases m <;> decide
theorem proxy_debt (a b c d e coin : Bool) :
    (coin && q5 a b c d e) = q5 (coin && a) (coin && b) (coin && c) (coin && d) (coin && e) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases coin <;> decide
theorem choose_no_regression (base alt : Nat) (eligible : Bool) :
    base ≤ (if eligible && decide (base < alt) then alt else base) := by
  split <;> simp_all <;> omega
theorem width : 865 + 10 + 13 + 1 = (889 : Nat) := by decide
#print axioms dot_add
#print axioms halfspace_linear
#print axioms anchor_reuse
#print axioms anchor_terminal
#print axioms proxy_and
#print axioms proxy_debt
#print axioms choose_no_regression
#print axioms width
end DerivativeAnchor
