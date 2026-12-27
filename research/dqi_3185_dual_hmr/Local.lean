import Init
namespace GVQCC.DualHMR3185
def dot2 (a b m n : Bool) : Bool := Bool.xor (a && m) (b && n)
theorem cxAdjoint (a b m n : Bool) :
    dot2 a (Bool.xor b a) m n = dot2 a b (Bool.xor m n) n := by
  cases a <;> cases b <;> cases m <;> cases n <;> decide
theorem transposeInvolution (m n : Bool) :
    Bool.xor (Bool.xor m n) n = m := by
  cases m <;> cases n <;> decide
theorem missingProductRepayment (x a b m : Bool) :
    Bool.xor (m && x) (m && (a && b)) = (m && Bool.xor x (a && b)) := by
  cases x <;> cases a <;> cases b <;> cases m <;> decide
theorem linearPhaseSplit (a b m n : Bool) :
    Bool.xor (a && m) (Bool.xor (b && n) (a && n)) =
      Bool.xor (a && Bool.xor m n) (b && n) := by
  cases a <;> cases b <;> cases m <;> cases n <;> decide
end GVQCC.DualHMR3185
#print axioms GVQCC.DualHMR3185.cxAdjoint
#print axioms GVQCC.DualHMR3185.transposeInvolution
#print axioms GVQCC.DualHMR3185.missingProductRepayment
#print axioms GVQCC.DualHMR3185.linearPhaseSplit
