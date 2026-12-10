import Lean
namespace DirectTranspose
theorem measuredAndDebt (a b coin : Bool) :
  Bool.xor ((a && b) && coin) ((a && b) && coin) = false := by
  cases a <;> cases b <;> cases coin <;> decide

theorem transposeScalar (g u v m : Bool) :
  ((u && v) && (g && m)) = (g && ((u && v) && m)) := by
  cases g <;> cases u <;> cases v <;> cases m <;> decide

theorem transposeDistributes (u v a b : Bool) :
  ((u && v) && Bool.xor a b) =
  Bool.xor ((u && v) && a) ((u && v) && b) := by
  cases u <;> cases v <;> cases a <;> cases b <;> decide

theorem staticDelta : 7338804 - 6982539 = 4095 * 87 := by decide
end DirectTranspose
