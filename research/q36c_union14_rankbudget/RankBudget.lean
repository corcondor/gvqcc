import Std
set_option autoImplicit false
namespace RankBudget

def cap (n : Nat) : Nat := min n 15
def countUpdate (b n : Nat) : Nat := max b (cap n)
def winnerUpdate (b w n v : Nat) : Nat :=
  if b < cap n then v else w
def stageFlag (b n : Nat) : Bool := decide (b < cap n)

theorem capped (n : Nat) : cap n ≤ 15 := by
  unfold cap
  omega
theorem count_nondecreasing (b n : Nat) : b ≤ countUpdate b n := by
  unfold countUpdate
  omega
theorem preserve_tie (b w n v : Nat) (h : cap n ≤ b) :
    winnerUpdate b w n v = w := by
  unfold winnerUpdate
  have hn : ¬ b < cap n := by omega
  simp [hn]
theorem replace_strict (b w n v : Nat) (h : b < cap n) :
    winnerUpdate b w n v = v := by simp [winnerUpdate, h]
theorem stage_flag_exact (b n : Nat) :
    stageFlag b n = decide (b < countUpdate b n) := by
  unfold stageFlag countUpdate
  by_cases h : b < cap n
  · have h' : b < max b (cap n) := by omega
    simp [h, h']
  · have h' : ¬ b < max b (cap n) := by omega
    simp [h, h']
theorem stale_flag_counterexample :
    (true || stageFlag 8 7) ≠ stageFlag 8 7 := by decide

def allocation : List Nat := [1,5,3,3,1,1,2,3,7,2,1,1,1,5]
theorem chart_count : allocation.length = 14 := by decide
theorem stage_count : allocation.sum = 36 := by decide
theorem nonempty_charts : allocation.all (fun x => decide (1 ≤ x ∧ x ≤ 7)) = true := by decide
theorem budget : (494443791 : Nat) < 499000000 := by decide
theorem reduction : (494958838 - 494443791 : Nat) = 515047 := by decide
#print axioms capped
#print axioms count_nondecreasing
#print axioms preserve_tie
#print axioms replace_strict
#print axioms stage_flag_exact
#print axioms stale_flag_counterexample
#print axioms chart_count
#print axioms stage_count
#print axioms nonempty_charts
#print axioms budget
#print axioms reduction
end RankBudget
