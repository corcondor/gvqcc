import Std
namespace MeasuredWindow

theorem phase_repayment (p q : Bool) :
    Bool.xor q (Bool.xor p q) = p := by
  cases p <;> cases q <;> decide

theorem guard_distribution (g p q : Bool) :
    (g && Bool.xor p q) = Bool.xor (g && p) (g && q) := by
  cases g <;> cases p <;> cases q <;> decide

theorem two_cubic_common_factor (a b c d : Bool) :
    Bool.xor (a && b && c) (a && b && d) =
      (a && b && Bool.xor c d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem measured_quartic (a b c d m : Bool) :
    Bool.xor (Bool.xor ((a && b) && c && d) (m && (a && b)))
      (m && a && b) = (a && b && c && d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases m <;> decide

theorem hmr_defect (m old new : Bool) :
    Bool.xor (m && old) (m && new) = (m && Bool.xor old new) := by
  cases m <;> cases old <;> cases new <;> decide

theorem two_debt_composition (a b c : Bool) :
    Bool.xor (Bool.xor a b) (Bool.xor b c) = Bool.xor a c := by
  cases a <;> cases b <;> cases c <;> decide

theorem guarded_paid_drop (g : Bool) (n : Nat) :
    (if g then n+1 else 0) = (if g then n else 0) + (if g then 1 else 0) := by
  cases g <;> rfl

#print axioms phase_repayment
#print axioms guard_distribution
#print axioms two_cubic_common_factor
#print axioms measured_quartic
#print axioms hmr_defect
#print axioms two_debt_composition
#print axioms guarded_paid_drop
end MeasuredWindow
