import Init
namespace GVQCC.RationalQuotient
-- Boolean coordinate laws only. No claim of full circuit refinement.
theorem anchorRecover (s g : Bool) :
    Bool.xor (Bool.xor s g) s = g := by
  cases s <;> cases g <;> decide
theorem valueRecover (s g : Bool) :
    Bool.xor (Bool.xor s g) g = s := by
  cases s <;> cases g <;> decide
theorem phasePullback (a y m : Bool) :
    (m && Bool.xor a y) = Bool.xor (m && a) (m && y) := by
  cases a <;> cases y <;> cases m <;> decide
theorem resetObstruction (x : Bool) :
    ((false : Bool) = x) ↔ x = false := by
  cases x <;> decide
end GVQCC.RationalQuotient
#print axioms GVQCC.RationalQuotient.anchorRecover
#print axioms GVQCC.RationalQuotient.valueRecover
#print axioms GVQCC.RationalQuotient.phasePullback
#print axioms GVQCC.RationalQuotient.resetObstruction
