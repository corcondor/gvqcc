import Std
set_option maxRecDepth 8192
namespace AdaptiveHermitianForest

def add (a b : Bool) : Bool := Bool.xor a b

def dot (indices : List Nat) (r x : Nat → Bool) : Bool :=
  match indices with
  | [] => false
  | i :: is => add (r i && x i) (dot is r x)

theorem xor4 (a b c d : Bool) :
    add (add a b) (add c d) = add (add a c) (add b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem mul_add (a b x : Bool) :
    (add a b && x) = add (a && x) (b && x) := by
  cases a <;> cases b <;> cases x <;> decide

theorem dot_add (is : List Nat) (r s x : Nat → Bool) :
    dot is (fun i => add (r i) (s i)) x = add (dot is r x) (dot is s x) := by
  induction is with
  | nil => rfl
  | cons i is ih =>
    simp only [dot, ih, mul_add]
    exact xor4 _ _ _ _

theorem variant_closed (is : List Nat) (r s x : Nat → Bool)
    (hr : dot is r x = false) (hs : dot is s x = false) :
    dot is (fun i => add (r i) (s i)) x = false := by
  rw [dot_add, hr, hs]
  rfl

def pick {α : Type} (valid : α → Bool) : List α → Option α
  | [] => none
  | x :: xs => if valid x then some x else pick valid xs

theorem pick_valid {α : Type} (valid : α → Bool) (xs : List α) (x : α)
    (h : pick valid xs = some x) : valid x = true := by
  induction xs with
  | nil => simp [pick] at h
  | cons a xs ih =>
    cases ha : valid a with
    | false =>
      simp [pick, ha] at h
      exact ih h
    | true =>
      simp [pick, ha] at h
      subst x
      exact ha

theorem pick_none {α : Type} (valid : α → Bool) (xs : List α)
    (h : pick valid xs = none) : ∀ x, x ∈ xs → valid x = false := by
  induction xs with
  | nil => simp
  | cons a xs ih =>
    cases ha : valid a with
    | true => simp [pick, ha] at h
    | false =>
      simp [pick, ha] at h
      intro x hx
      simp only [List.mem_cons] at hx
      rcases hx with hx | hx
      · subst x; exact ha
      · exact ih h x hx

def q5 (a b c d e : Bool) : Bool := add (add (add (add a b) c) d) e

theorem start_erase (a b c d e : Bool) :
    add (add (add (add (add e (q5 a b c d e)) a) b) c) d = false := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> decide

theorem proxy_and (a b c d e f m : Bool) :
    (a && b && c && d && q5 a b c d e && f && m) =
    (a && b && c && d && e && f && m) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases f <;> cases m <;> decide

theorem proxy_debt (a b c d e coin : Bool) :
    (coin && q5 a b c d e) =
    q5 (coin && a) (coin && b) (coin && c) (coin && d) (coin && e) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases coin <;> decide

theorem proxy_load_and_clear (q : Bool) :
    add false q = q ∧ add q q = false := by
  cases q <;> decide

theorem guarded_exact (g a b c d e f m : Bool) :
    (a && b && c && d && (if g then q5 a b c d e else e) && f && m) =
    (a && b && c && d && e && f && m) := by
  cases g <;> cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases f <;> cases m <;> decide

theorem paid_delta (base enabled : Nat) (h : enabled ≤ base) :
    base - (base - enabled) = enabled := by omega

theorem capacity : 865 + 10 + 14 = (889 : Nat) := by decide

#print axioms dot_add
#print axioms variant_closed
#print axioms pick_valid
#print axioms pick_none
#print axioms start_erase
#print axioms proxy_and
#print axioms proxy_debt
#print axioms proxy_load_and_clear
#print axioms guarded_exact
#print axioms paid_delta
#print axioms capacity

end AdaptiveHermitianForest
