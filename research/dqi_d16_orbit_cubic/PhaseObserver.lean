import Std
namespace GVQCC.D16Fusion
theorem cz_observer (base prod spectator : Bool) :
    xor ((xor base prod) && spectator) (base && spectator) =
      (prod && spectator) := by
  cases base <;> cases prod <;> cases spectator <;> decide
theorem hmr_debt (base prod coin : Bool) :
    xor (coin && xor base prod) (coin && base) = (coin && prod) := by
  cases base <;> cases prod <;> cases coin <;> decide
theorem gauge_fixed (l m delta : Bool) :
    xor (xor l delta) (xor m delta) = xor l m := by
  cases l <;> cases m <;> cases delta <;> decide
theorem product_delta (a b da db : Bool) :
    xor ((xor a da) && (xor b db)) (a && b) =
      xor (xor (a && db) (b && da)) (da && db) := by
  cases a <;> cases b <;> cases da <;> cases db <;> decide
#print axioms cz_observer
#print axioms hmr_debt
#print axioms gauge_fixed
#print axioms product_delta
end GVQCC.D16Fusion
