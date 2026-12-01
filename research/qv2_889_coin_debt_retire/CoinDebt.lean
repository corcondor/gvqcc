import Std
namespace CoinDebt
def bx (a b : Bool) : Bool := Bool.xor a b

theorem factor_coin (m a b : Bool) :
    bx (m && a) (m && b) = (m && bx a b) := by
  cases m <;> cases a <;> cases b <;> decide

theorem phase_repayment (m value debt phase : Bool) (h : value = debt) :
    bx (bx phase (m && value)) (m && debt) = phase := by
  subst debt
  cases m <;> cases value <;> cases phase <;> decide

theorem coherent_reset (v c : Bool) (h : v = c) : bx v c = false := by
  subst c
  cases v <;> decide

theorem dirty_cache_phase (h p m phase : Bool) :
    bx (bx phase (m && bx h p)) (m && bx h p) = phase := by
  cases h <;> cases p <;> cases m <;> cases phase <;> decide

theorem duplicate_release (t p : Bool) :
    bx (bx p (bx t p)) t = false := by
  cases t <;> cases p <;> decide

theorem common_phase_union (a b c d g h : Bool) :
    bx (g && a && b && c) (h && a && b && d) =
      ((g || h) && a && b && (if g then bx c (h && d) else d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases g <;> cases h <;> decide

#print axioms factor_coin
#print axioms phase_repayment
#print axioms coherent_reset
#print axioms dirty_cache_phase
#print axioms duplicate_release
#print axioms common_phase_union
end CoinDebt
