import Std
set_option warningAsError true
namespace BalancedDQI

theorem and_assoc3 (a b c : Bool) :
    (a && (b && c)) = ((a && b) && c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem and_front_swap (a b c : Bool) :
    (a && (b && c)) = (b && (a && c)) := by
  cases a <;> cases b <;> cases c <;> decide

def allAnd : List Bool → Bool
  | [] => true
  | a :: xs => a && allAnd xs

theorem allAnd_append (a b : List Bool) :
    allAnd (a ++ b) = (allAnd a && allAnd b) := by
  induction a with
  | nil => simp [allAnd]
  | cons x xs ih =>
    change (x && allAnd (xs ++ b)) = ((x && allAnd xs) && allAnd b)
    rw [ih]
    exact and_assoc3 x (allAnd xs) (allAnd b)

theorem allAnd_perm {a b : List Bool} (h : List.Perm a b) :
    allAnd a = allAnd b := by
  induction h with
  | nil => rfl
  | cons x p ih => simp only [allAnd,ih]
  | swap x y xs => exact and_front_swap _ _ _
  | trans p q hp hq => exact hp.trans hq

inductive Tree where
  | leaf (v : Bool)
  | node (a b : Tree)

def leaves : Tree → List Bool
  | .leaf v => [v]
  | .node a b => leaves a ++ leaves b

def eval : Tree → Bool
  | .leaf v => v
  | .node a b => eval a && eval b

theorem eval_leaves (t : Tree) : eval t = allAnd (leaves t) := by
  induction t with
  | leaf v => simp [eval,leaves,allAnd]
  | node a b ha hb =>
    simp only [eval,leaves,allAnd_append,ha,hb]

theorem tree_reorder (a b : Tree) (h : List.Perm (leaves a) (leaves b)) :
    eval a = eval b := by
  rw [eval_leaves,eval_leaves]
  exact allAnd_perm h

theorem forest_merge (a b : Bool) (xs : List Bool) :
    allAnd (a :: b :: xs) = allAnd ((a && b) :: xs) :=
  and_assoc3 a b (allAnd xs)

/-- Clean AND computation, HMR, CZ debt. The result does not depend on the coin. -/
theorem clean_node_repay (a b m : Bool) :
    (((false ^^ (a && b)) && m) ^^ (m && a && b)) = false := by
  cases a <;> cases b <;> cases m <;> decide

theorem phase_repay_context (a b m phase : Bool) :
    ((phase ^^ (m && (a && b))) ^^ (m && a && b)) = phase := by
  cases a <;> cases b <;> cases m <;> cases phase <;> decide

/-- If the product is unchanged across both guard regions and a live scratch
    line is available, compute on the union, not once per guard. -/
theorem guard_union_product (a b g h : Bool) :
    (((g || h) && a && b) && g) = (g && a && b) ∧
    (((g || h) && a && b) && h) = (h && a && b) := by
  cases a <;> cases b <;> cases g <;> cases h <;> decide

theorem guard_cost (g h : Bool) :
    (if g || h then 1 else 0 : Nat) ≤
    (if g then 1 else 0) + (if h then 1 else 0) := by
  cases g <;> cases h <;> decide

theorem chain_budget :
    13 - 3 = (10 : Nat) ∧ 4025 * 11 = (44275 : Nat) ∧
    4025 * (10 - 3) = (28175 : Nat) := by decide

#print axioms and_assoc3
#print axioms and_front_swap
#print axioms allAnd_append
#print axioms allAnd_perm
#print axioms eval_leaves
#print axioms tree_reorder
#print axioms forest_merge
#print axioms clean_node_repay
#print axioms phase_repay_context
#print axioms guard_union_product
#print axioms guard_cost
#print axioms chain_budget
end BalancedDQI
