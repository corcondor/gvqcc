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

/-- Evaluate the three-root forest before the terminal phase. -/
def forestEval : List Tree → Bool
  | [] => true
  | t :: ts => eval t && forestEval ts

def forestLeaves : List Tree → List Bool
  | [] => []
  | t :: ts => leaves t ++ forestLeaves ts

theorem forest_eval_leaves (ts : List Tree) :
    forestEval ts = allAnd (forestLeaves ts) := by
  induction ts with
  | nil => rfl
  | cons t ts ih => simp only [forestEval, forestLeaves, allAnd_append, eval_leaves, ih]

theorem forest_permutation (ts us : List Tree)
    (h : List.Perm (forestLeaves ts) (forestLeaves us)) :
    forestEval ts = forestEval us := by
  rw [forest_eval_leaves, forest_eval_leaves]
  exact allAnd_perm h

/-- Each triple is the actual surviving pair of factors and its HMR coin.
The physical certificate checks the two factor wires are still live. -/
def repayAll : List (Bool × Bool × Bool) → Bool → Bool
  | [], p => p
  | x :: xs, p =>
    repayAll xs ((p ^^ (x.2.2 && (x.1 && x.2.1))) ^^
      (x.2.2 && x.1 && x.2.1))

theorem repay_all (xs : List (Bool × Bool × Bool)) (p : Bool) :
    repayAll xs p = p := by
  induction xs generalizing p with
  | nil => rfl
  | cons x xs ih =>
    simp only [repayAll, phase_repay_context]
    exact ih p

def blockPhase (g p : Bool) (ts : List Tree)
    (ds : List (Bool × Bool × Bool)) : Bool :=
  if g then repayAll ds (p ^^ forestEval ts) else p

theorem guarded_forest_eq (g p : Bool) (ts us : List Tree)
    (ds es : List (Bool × Bool × Bool))
    (h : List.Perm (forestLeaves ts) (forestLeaves us)) :
    blockPhase g p ts ds = blockPhase g p us es := by
  simp only [blockPhase, repay_all, forest_permutation ts us h]

def guardPaid (b : Bool) : Nat := if b then 1 else 0
theorem guard_union_exact (g h : Bool) :
    guardPaid g + guardPaid h =
      guardPaid (g || h) + guardPaid (g && h) := by
  cases g <;> cases h <;> decide

theorem merged_resource_budget :
    498765929 - 226622 = (498539307 : Nat) ∧
    498539307 < (499000000 : Nat) ∧
    499000000 - 498539307 = (460693 : Nat) ∧
    4025 * 31 = (124775 : Nat) ∧
    4025 * 10 = (40250 : Nat) := by decide

#print axioms forest_eval_leaves
#print axioms forest_permutation
#print axioms repay_all
#print axioms guarded_forest_eq
#print axioms guard_union_exact
#print axioms merged_resource_budget
end BalancedDQI
