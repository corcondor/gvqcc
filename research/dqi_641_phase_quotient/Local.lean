import Init
namespace GVQCC.PhaseQuotient
theorem cxTransport (a b da db : Bool) :
    Bool.xor (Bool.xor a da) (Bool.xor b db) =
    Bool.xor (Bool.xor a b) (Bool.xor da db) := by
  cases a <;> cases b <;> cases da <;> cases db <;> decide
theorem ccxTargetTransport (a b t d h : Bool) :
    Bool.xor (Bool.xor t d) (h && a && b) =
    Bool.xor (Bool.xor t (h && a && b)) d := by
  cases a <;> cases b <;> cases t <;> cases d <;> cases h <;> decide
theorem pureTranslation (a b d : Bool) :
    Bool.xor (Bool.xor a d) (Bool.xor b d) = Bool.xor a b := by
  cases a <;> cases b <;> cases d <;> decide
theorem conditionalSwapTranslation (a b d h : Bool) :
    (if h then Bool.xor b d else Bool.xor a d) =
    Bool.xor (if h then b else a) d := by
  cases a <;> cases b <;> cases d <;> cases h <;> decide
theorem fanoutConjugation (a b t u h : Bool) :
    Bool.xor (Bool.xor u t) (Bool.xor t (h && a && b)) =
    Bool.xor u (h && a && b) := by
  cases a <;> cases b <;> cases t <;> cases u <;> cases h <;> decide
theorem adjointMask (a b m : Bool) :
    (m && Bool.xor a b) = Bool.xor (m && a) (m && b) := by
  cases a <;> cases b <;> cases m <;> decide
end GVQCC.PhaseQuotient
#print axioms GVQCC.PhaseQuotient.cxTransport
#print axioms GVQCC.PhaseQuotient.ccxTargetTransport
#print axioms GVQCC.PhaseQuotient.pureTranslation
#print axioms GVQCC.PhaseQuotient.conditionalSwapTranslation
#print axioms GVQCC.PhaseQuotient.fanoutConjugation
#print axioms GVQCC.PhaseQuotient.adjointMask
