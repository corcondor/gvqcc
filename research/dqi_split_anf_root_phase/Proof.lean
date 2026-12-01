import Std
namespace SplitANF

def anfEval : List Bool → (List Bool → Bool) → Bool
  | [], f => f []
  | x::xs, f =>
    anfEval xs (fun ys => f (false::ys)) ^^
      (x && anfEval xs (fun ys => f (false::ys) ^^ f (true::ys)))

-- The recursive Boolean Möbius expansion evaluates the arbitrary truth table.
theorem anf_correct (xs : List Bool) (f : List Bool → Bool) :
    anfEval xs f = f xs := by
  induction xs generalizing f with
  | nil => rfl
  | cons x xs ih =>
    simp only [anfEval, ih]
    cases x <;> cases h0 : f (false::xs) <;> cases h1 : f (true::xs) <;> simp_all

theorem mobius_pair (a b : Bool) : (a, a ^^ (a ^^ b)) = (a,b) := by
  cases a <;> cases b <;> decide

-- Classically controlled phase cancellation for an arbitrary dirty cache line.
theorem dirty_echo (p m h d v : Bool) :
    ((p ^^ (m && h && d)) ^^ (m && h && (d ^^ v))) =
      (p ^^ (m && h && v)) := by
  cases p <;> cases m <;> cases h <;> cases d <;> cases v <;> decide

theorem dirty_restore (d v : Bool) : ((d ^^ v) ^^ v) = d := by
  cases d <;> cases v <;> decide

-- Each measured clean product is erased, with CZ repayment on the two parents.
theorem hmr_product (p m a b : Bool) :
    ((p ^^ (m && (a && b))) ^^ (m && a && b)) = p := by
  cases p <;> cases m <;> cases a <;> cases b <;> decide

theorem split_monomial (a b e m : Bool) :
    (m && b && (e && a)) = (m && e && (a && b)) := by
  cases a <;> cases b <;> cases e <;> cases m <;> decide

def foldPhase {α : Type} (f : α → Bool) : List α → Bool
  | [] => false
  | x::xs => f x ^^ foldPhase f xs

theorem compose_phase {α : Type} (f g : α → Bool) (xs : List α)
    (h : ∀ x ∈ xs, f x = g x) : foldPhase f xs = foldPhase g xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    have hx : f x = g x := h x (by simp)
    have ht : ∀ y ∈ xs, f y = g y := by
      intro y hy
      exact h y (by simp [hy])
    simp only [foldPhase,hx,ih ht]

theorem cost896 :
    (24 : Nat)*35+49+7=896 ∧
    12*(2^4-1)-49=131 ∧
    2^8-1-8=247 ∧
    35*(49+2*131+2*247)=28175 := by decide

#print axioms anf_correct
#print axioms mobius_pair
#print axioms dirty_echo
#print axioms dirty_restore
#print axioms hmr_product
#print axioms split_monomial
#print axioms compose_phase
#print axioms cost896
end SplitANF
