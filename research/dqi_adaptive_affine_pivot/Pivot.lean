import Std
namespace AdaptiveAffinePivot

def sel (s c : Bool) : Bool := !s && c
def pivot (s p c x : Bool) : Bool := if sel s c then x else p
def other (s p c x : Bool) : Bool := if sel s c then p else x

theorem first_active_step (s p c x : Bool) :
    (((s || c) && pivot s p c x) ^^ ((c ^^ sel s c) && other s p c x)) =
    ((s && p) ^^ (c && x)) := by
  cases s <;> cases p <;> cases c <;> cases x <;> decide

def dot : List (Bool × Bool) → Bool
  | [] => false
  | (c,x) :: xs => (c && x) ^^ dot xs

def foldPivot (s p : Bool) : List (Bool × Bool) → Bool
  | [] => s && p
  | (c,x) :: xs =>
    ((c ^^ sel s c) && other s p c x) ^^
      foldPivot (s || c) (pivot s p c x) xs

theorem fold_pivot_correct (xs : List (Bool × Bool)) (s p : Bool) :
    foldPivot s p xs = ((s && p) ^^ dot xs) := by
  induction xs generalizing s p with
  | nil => cases s <;> cases p <;> rfl
  | cons a xs ih =>
    rcases a with ⟨c,x⟩
    simp only [foldPivot, dot, ih]
    cases s <;> cases p <;> cases c <;> cases x <;> cases dot xs <;> decide

theorem restore_cx (p x c : Bool) :
    ((p ^^ (c && x)) ^^ (c && x)) = p := by
  cases p <;> cases x <;> cases c <;> decide

theorem swap_involution (s x y : Bool) :
    (if s then (if s then x else y) else (if s then y else x)) = x := by
  cases s <;> cases x <;> cases y <;> decide

theorem phase_leaf (f g p : Bool) :
    ((f && g) && p) = (f && (g && p)) := by
  cases f <;> cases g <;> cases p <;> decide

theorem dirty_echo (f d p : Bool) :
    ((f && d) ^^ (f && (d ^^ p))) = (f && p) := by
  cases f <;> cases d <;> cases p <;> decide

theorem mask_prune (used c d p : Bool) (h : c = true → used = true) :
    ((c && d) ^^ (c && (d ^^ (used && p)))) = (c && p) := by
  cases used <;> cases c <;> cases d <;> cases p <;> simp_all

theorem hmr_repay (a b m : Bool) :
    ((m && (a && b)) ^^ ((m && a) && b)) = false := by
  cases a <;> cases b <;> cases m <;> decide

theorem budgets :
    (12 + 3 : Nat) = 15 ∧
    12 + 2 * 235 + 2 * 12 * 15 = 842 ∧
    34 * 842 + 831 + 17 * (41 + 3 * 42) = 32298 ∧
    840 + 10 + 46 = 896 := by decide

#print axioms first_active_step
#print axioms fold_pivot_correct
#print axioms restore_cx
#print axioms swap_involution
#print axioms phase_leaf
#print axioms dirty_echo
#print axioms mask_prune
#print axioms hmr_repay
#print axioms budgets
end AdaptiveAffinePivot
