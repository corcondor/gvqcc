import Std
namespace QV2JointMaskReuse

-- A conditional shear never changes whether its two-bit source/target word is zero.
-- The guard is arbitrary, and the source and target are distinct bits.
theorem conditional_shear_zero (x y g : Bool) :
    (x == false && (y ^^^ (x && g)) == false) =
    (x == false && y == false) := by
  cases x <;> cases y <;> cases g <;> decide

-- Strict improvement retains the baseline on ties.
def chooseScore (old next : Nat) : Nat := if old < next then next else old

theorem chooseScore_ge (old next : Nat) : old ≤ chooseScore old next := by
  unfold chooseScore
  split <;> omega

theorem chooseScore_four (a b c d : Nat) :
    a ≤ chooseScore (chooseScore (chooseScore a b) c) d := by
  exact Nat.le_trans (chooseScore_ge a b)
    (Nat.le_trans (chooseScore_ge (chooseScore a b) c)
      (chooseScore_ge (chooseScore (chooseScore a b) c) d))

-- A fixed-capacity replacement removes one active interval and adds another.
theorem replace_cardinality (n : Nat) (h : 0 < n) : n - 1 + 1 = n := by
  omega

end QV2JointMaskReuse
