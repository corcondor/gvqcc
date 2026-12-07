import Std

namespace QV2.CommutingXor

theorem duplicate_target_update (target source intervening : Bool) :
    Bool.xor (Bool.xor (Bool.xor target source) intervening) source
      = Bool.xor target intervening := by
  cases target <;> cases source <;> cases intervening <;> rfl

theorem guarded_same_target (enabled source target intervening : Bool) :
    Bool.xor (Bool.xor (Bool.xor target (enabled && source)) intervening) (enabled && source)
      = Bool.xor target intervening := by
  cases enabled <;> cases source <;> cases target <;> cases intervening <;> rfl

#print axioms duplicate_target_update
#print axioms guarded_same_target

end QV2.CommutingXor
