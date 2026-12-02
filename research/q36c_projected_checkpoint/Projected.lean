import Std
namespace ProjectedCheckpoint

def rows : List Nat := [1,2048,1024,512,256,128,64,2080,1040,2568,1284,642]
def inverseRows : List Nat := [1,2088,1044,522,260,130,64,32,16,8,4,2]
def rowProduct (a : Nat) : Nat :=
  (List.range 12).foldl (fun z k =>
    if a.testBit k then Nat.xor z (rows[k]!) else z) 0

-- Exact binary inverse certificate for the low output bit of the
-- GF(4096) polynomial-basis multiplication matrix.
theorem inverse_certificate :
    (List.range 12).all (fun i =>
      decide (rowProduct (inverseRows[i]!) = 2^i)) = true := by decide

theorem bit_budget : 3 * 12 + 11 = (47 : Nat) := by decide
theorem projection_cost : 4 * 42 - 12 = (156 : Nat) := by decide
theorem eight_stage_cost :
    244 * 42 = (10248 : Nat) ∧
    205 * 42 + (38 * 42 - 156) = 10050 ∧
    10248 - 10050 = 198 := by decide
theorem six_stage_cost :
    189 * 42 + 12 = 173 * 42 + (20 * 42 - 156) := by decide
theorem repay (m a b c : Bool) :
    (m && Bool.xor (a && b) c) =
      Bool.xor (m && a && b) (m && c) := by
  cases m <;> cases a <;> cases b <;> cases c <;> decide
theorem zero_measurement_phase (coin phase : Bool) :
    Bool.xor phase (false && coin) = phase := by
  cases coin <;> cases phase <;> decide
theorem integration_counts :
    (80627 - 28 : Nat) = 80599 ∧
    (132187716 - 28 : Nat) = 132187688 ∧
    311868 + 6719 = (318587 : Nat) := by decide
#print axioms inverse_certificate
#print axioms eight_stage_cost
#print axioms repay
#print axioms zero_measurement_phase
end ProjectedCheckpoint
