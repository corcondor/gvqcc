import Std
namespace MaskPortfolio
def b (g : Bool) : Int := if g then 1 else 0
def ccx (g p s : Bool) : Int :=
  (if g then 5 else 0) +
  (if g || (s && !p) then (if p then 4 else 5) else 0)
def penalty (g p s : Bool) : Int :=
  if !g then (if p then 1 else if s then 5 else 0) else 0
theorem cell_cost (g p s : Bool) :
    ccx g p s = 10 * b g - b p + penalty g p s := by
  cases g <;> cases p <;> cases s <;> decide
def select : List Int → Int → Int
  | [], x => x
  | y :: ys, x => select ys (if y < x then y else x)
theorem choose_le (xs : List Int) (x : Int) : select xs x ≤ x := by
  induction xs generalizing x with
  | nil => simp [select]
  | cons y ys ih =>
    simp only [select]
    split
    · rename_i h
      have hh := ih y
      omega
    · exact ih x
theorem score_order (base mx n m q r : Int) (h : mx-n+q ≤ mx-m+r) :
    base-n+q ≤ base-m+r := by omega
theorem score_range : 241+5*4026 < (2:Nat)^15 := by decide
theorem width : 865 + 10 + 14 = (889:Nat) := by decide
#print axioms cell_cost
#print axioms choose_le
#print axioms score_order
#print axioms score_range
#print axioms width
end MaskPortfolio
