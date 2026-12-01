import Std
set_option warningAsError true
namespace FullGauge
def count (words : List Nat) (a : Nat) : Nat := (words.filter (fun x => x == a)).length
def cost (words : List Nat) (a : Nat) : Nat := 11 * (words.length - count words a)
theorem mode_cost (words : List Nat) (old chosen : Nat)
    (h : ∀ a : Nat, a < 4096 → count words a ≤ count words chosen)
    (ho : old < 64) : cost words chosen ≤ cost words old := by
  have hc : count words old ≤ count words chosen := h old (by omega)
  unfold cost
  omega
theorem xor_cancel (x a : Bool) : ((x != a) != a) = x := by
  cases x <;> cases a <;> decide
theorem phase_split (m d x : Bool) :
    (m && x) = (((m != d) && x) != (d && x)) := by
  cases m <;> cases d <;> cases x <;> decide
def cmpStep (gt a b : Bool) : Bool := if a != b then a else gt
theorem cmpStep_correct (gt a b : Bool) :
    cmpStep gt a b = ((a && !b) || ((a == b) && gt)) := by
  cases gt <;> cases a <;> cases b <;> decide
theorem compare_exchange (x y : Nat) : min x y ≤ max x y := by omega
theorem compare_exchange_conserves_sum (x y : Nat) : min x y + max x y = x + y := by omega
theorem carry_step (x c : Bool) :
    (if x then 1 else 0 : Nat) + (if c then 1 else 0 : Nat) =
    (if x != c then 1 else 0) + 2 * (if x && c then 1 else 0) := by
  cases x <;> cases c <;> decide
theorem run_cost_nonincrease (n old new : Nat) (h : old ≤ new) :
    11 * (n - new) ≤ 11 * (n - old) := by omega
#print axioms mode_cost
#print axioms xor_cancel
#print axioms phase_split
#print axioms cmpStep_correct
#print axioms compare_exchange
#print axioms compare_exchange_conserves_sum
#print axioms carry_step
#print axioms run_cost_nonincrease
end FullGauge
