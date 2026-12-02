import Std
set_option autoImplicit false
namespace Chem3225
theorem mixed (a b h k : Bool) :
  Bool.xor ((Bool.xor a k) && (Bool.xor b h))
    (Bool.xor (a && b) (h && k)) =
    Bool.xor (a && h) (b && k) := by
  cases a <;> cases b <;> cases h <;> cases k <;> decide
theorem shared_factor (a b c : Bool) :
    Bool.xor (a && b) (a && c) = (a && Bool.xor b c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem polar (a b : Bool) :
  Bool.xor (a && Bool.xor a b) a = (a && b) := by
  cases a <;> cases b <;> decide
theorem dirty_fanout (t u a b : Bool) :
    Bool.xor (Bool.xor u t) (Bool.xor t (a && b)) =
    Bool.xor u (a && b) := by
  cases t <;> cases u <;> cases a <;> cases b <;> decide
theorem hmr_repay (m a b : Bool) :
    Bool.xor (m && (a && b)) (m && (a && b)) = false := by
  cases m <;> cases a <;> cases b <;> decide
theorem commute (p a b : Bool) :
    Bool.xor (Bool.xor p a) b = Bool.xor (Bool.xor p b) a := by
  cases p <;> cases a <;> cases b <;> decide
-- Concrete output covectors from the six newly extracted pair candidates.
def maskPairs : List (Nat × Nat) :=
  [(536870914,4),(4194306,4),(536870914,4),
   (536870914,4),(536870914,4),(536870914,4)]
def independentByBits (p : Nat × Nat) : Bool :=
  Nat.testBit p.1 1 && !(Nat.testBit p.2 1) &&
  !(Nat.testBit p.1 2) && Nat.testBit p.2 2
theorem actual_mask_certificate : maskPairs.all independentByBits = true := by decide
-- Restricted abstract pair, with independent required output bits.
theorem one_rank_one_not_two :
    ∀ (u v f01 f10 : Bool),
      ¬ ((f01 && u) = false ∧ (f01 && v) = true ∧
         (f10 && u) = true ∧ (f10 && v) = false) := by decide
#print axioms mixed
#print axioms shared_factor
#print axioms polar
#print axioms dirty_fanout
#print axioms hmr_repay
#print axioms commute
#print axioms actual_mask_certificate
#print axioms one_rank_one_not_two
end Chem3225
