import Std
set_option warningAsError true
namespace AdaptiveDirty
def p (x y : Bool) : Bool := x && y
def chart (b c x y : Bool) : Bool := (c != b) != p x y
theorem chart_involution (b c x y : Bool) :
    chart b (chart b c x y) x y = c := by
  cases b <;> cases c <;> cases x <;> cases y <;> decide
theorem nested_phase (b c x y : Bool) (h : b = true → c = true) :
    (b && !x && !y) =
    (((b != (b && x)) != (b && y)) != (b && chart b c x y)) := by
  cases b <;> cases c <;> cases x <;> cases y <;> simp_all [chart,p]
theorem recover_middle (b c x y : Bool) :
    ((chart b c x y != c) != p x y) = b := by
  cases b <;> cases c <;> cases x <;> cases y <;> decide
theorem legal_top (u v : Bool) (h : (u && v) = false) :
    (!(u || v)) = (!(u != v)) := by
  cases u <;> cases v <;> simp_all
def chosen (m b c x y : Bool) : Bool := if m then chart b c x y else b
def firstFix (b c x y : Bool) : Bool :=
    ((b != (b && x)) != (b && y)) != (b && chart b c x y)
def phase (b c x y m r n : Bool) : Bool :=
  (((((m && b && !x && !y) != (m && firstFix b c x y)) !=
       (m && r && b)) !=
       (m && r && ((chart b c x y != c) != p x y))) !=
       (n && chosen m b c x y)) !=
       ((n && b) != (m && n && (c != p x y)))
theorem all_branch_phase (b c x y m r n : Bool)
    (h : b = true → c = true) : phase b c x y m r n = false := by
  cases b <;> cases c <;> cases x <;> cases y <;> cases m <;> cases r <;> cases n <;> simp_all [phase,firstFix,chosen,chart,p]
def paid (b : Bool) : Nat := if b then 1 else 0
theorem paired_paid (m n : Bool) :
    paid m + paid n = paid n + paid m := by
  cases m <;> cases n <;> decide
theorem persistent_cache (a b x y : Bool) (h : a = true → b = true) :
    (a && !x && !y) =
    (((a && (x && (y != b))) != a) != (a && y)) := by
  cases a <;> cases b <;> cases x <;> cases y <;> simp_all
#print axioms chart_involution
#print axioms nested_phase
#print axioms recover_middle
#print axioms legal_top
#print axioms all_branch_phase
#print axioms paired_paid
#print axioms persistent_cache
end AdaptiveDirty
