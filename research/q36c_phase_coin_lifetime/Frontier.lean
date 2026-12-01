import Std
set_option autoImplicit false
namespace CoinFrontier
def x (a b : Bool) : Bool := Bool.xor a b
-- Invariant: old phase xor current pairing of data and mask equals new phase.
theorem z_absorb (h m g : Bool) :
    x (g && h) (x m g && h) = (m && h) := by
  cases h <;> cases m <;> cases g <;> decide
theorem translation (h m u : Bool) :
    (m && x h u) = x (m && h) (m && u) := by
  cases h <;> cases m <;> cases u <;> decide
theorem controlled_translation (h m g a b : Bool) :
    (m && x h (g && a && b)) =
      x (m && h) (m && g && a && b) := by
  cases h <;> cases m <;> cases g <;> cases a <;> cases b <;> decide
theorem dual_cx (a b m n g : Bool) :
    x (x m (g && n) && a) (n && x b (g && a)) =
      x (m && a) (n && b) := by
  cases a <;> cases b <;> cases m <;> cases n <;> cases g <;> decide
theorem dual_swap (a b m n : Bool) :
    x (n && b) (m && a) = x (m && a) (n && b) := by
  cases a <;> cases b <;> cases m <;> cases n <;> decide
theorem toggle_inverse (m g : Bool) : x (x m g) g = m := by
  cases m <;> cases g <;> decide
theorem guarded_dual_inverse (m n g : Bool) :
    x (x m (g && n)) (g && n) = m := by
  cases m <;> cases n <;> cases g <;> decide
-- The early coin is not assumed equal to the late coin: the latter is
-- obtained by adding the intervening phase observer to the former.
theorem coin_relabel (v u g h r : Bool) :
    x (x (g && v) (h && x v u)) (x (x r g) h && x v u) =
      x (r && v) (x r g && u) := by
  cases v <;> cases u <;> cases g <;> cases h <;> cases r <;> decide
#print axioms z_absorb
#print axioms translation
#print axioms controlled_translation
#print axioms dual_cx
#print axioms dual_swap
#print axioms toggle_inverse
#print axioms guarded_dual_inverse
#print axioms coin_relabel
end CoinFrontier
