import Std
namespace ProjectiveHermitian
-- The affine offset is carried separately, so parity correction is exact.
def bx (a b : Bool) : Bool := Bool.xor a b
theorem polar_offset (a b u v : Bool) :
    (bx a u && bx b v) =
      bx (a && b) (bx (a && v) (bx (u && b) (u && v))) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide
theorem mask_parity (p q m n : Bool) :
    bx (m && p) (n && p) = (bx m n && p) := by
  cases p <;> cases q <;> cases m <;> cases n <;> decide
theorem dirty_echo (d s w : Bool) :
    bx (d && w) (bx d s && w) = (s && w) := by
  cases d <;> cases s <;> cases w <;> decide
#print axioms polar_offset
#print axioms mask_parity
#print axioms dirty_echo
end ProjectiveHermitian
