import Std
namespace GVQCC.D16Exact
theorem pooled (f u v w m n : Bool) :
    ((m && (f && u && v)) ^^ (n && (f && u && w))) =
    (f && u && ((m && v) ^^ (n && w))) := by
  cases f <;> cases u <;> cases v <;> cases w <;> cases m <;> cases n <;> rfl

theorem zero_mask (f u : Bool) : (f && u && false) = false := by
  cases f <;> cases u <;> rfl

theorem ternary_debt (a b c m : Bool) :
    (m && ((a && b) && c)) = ((m && a) && b && c) := by
  cases a <;> cases b <;> cases c <;> cases m <;> rfl

theorem parity_share (a b c d : Bool) :
    ((a ^^ b) ^^ (c ^^ d)) = ((a ^^ c) ^^ (b ^^ d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> rfl

theorem strict_cost (a b : Nat) (ha : a ≤ 4026) (hb : b ≤ 4026) (h : a < b) :
    11 * (4026 - b) < 11 * (4026 - a) := by omega

theorem instructions_saved : (42578 : Nat) - 9684 = 32894 := by decide
end GVQCC.D16Exact
#print axioms GVQCC.D16Exact.pooled
#print axioms GVQCC.D16Exact.zero_mask
#print axioms GVQCC.D16Exact.ternary_debt
#print axioms GVQCC.D16Exact.parity_share
#print axioms GVQCC.D16Exact.strict_cost
#print axioms GVQCC.D16Exact.instructions_saved
