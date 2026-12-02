import Std
set_option autoImplicit false
namespace OutputTensor
theorem paired_mixed (a b h k : Bool) :
  Bool.xor ((Bool.xor a k) && (Bool.xor b h))
    (Bool.xor (a && b) (h && k)) = Bool.xor (a && h) (b && k) := by
  cases a <;> cases b <;> cases h <;> cases k <;> decide
theorem left_factor (a b c : Bool) :
  Bool.xor (a && b) (a && c) = (a && Bool.xor b c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem polar_repayment (a b : Bool) :
  Bool.xor (a && Bool.xor a b) a = (a && b) := by
  cases a <;> cases b <;> decide
theorem gauge_roundtrip (d t change : Bool) :
  Bool.xor (Bool.xor (Bool.xor d t) change) (Bool.xor d change) = t := by
  cases d <;> cases t <;> cases change <;> decide
theorem hmr_repay (m a b : Bool) :
  Bool.xor (m && (a && b)) (m && (a && b)) = false := by
  cases m <;> cases a <;> cases b <;> decide
theorem dirty_fanout (t u a b : Bool) :
  Bool.xor (Bool.xor u t) (Bool.xor t (a && b)) = Bool.xor u (a && b) := by
  cases t <;> cases u <;> cases a <;> cases b <;> decide
#print axioms paired_mixed
#print axioms left_factor
#print axioms polar_repayment
#print axioms gauge_roundtrip
#print axioms hmr_repay
#print axioms dirty_fanout
end OutputTensor
