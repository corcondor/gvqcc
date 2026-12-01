import Std
namespace JointPhaseFunctionalRank

def bit (b : Bool) : Nat := if b then 1 else 0

theorem phase_fusion (a b f : Bool) :
    Bool.xor (a && f) (b && f) = (Bool.xor a b && f) := by
  cases a <;> cases b <;> cases f <;> rfl

theorem paid_overlap (a b : Bool) :
    bit a + bit b = bit (Bool.xor a b) + 2 * bit (a && b) := by
  cases a <;> cases b <;> decide

theorem exclusive_no_gain (a b : Bool) (h : (a && b) = false) :
    bit a + bit b = bit (Bool.xor a b) := by
  have t := paid_overlap a b
  rw [h] at t
  simpa [bit] using t

theorem tensor_share (a b x y u v : Bool) :
    Bool.xor (a && (x && y) && u) (b && (x && y) && v) =
      ((x && y) && Bool.xor (a && u) (b && v)) := by
  cases a <;> cases b <;> cases x <;> cases y <;> cases u <;> cases v <;> rfl

theorem cache_paid_overlap (a b : Bool) :
    bit a + bit b = bit (a || b) + bit (a && b) := by
  cases a <;> cases b <;> decide

theorem guarded_transfer (m f g : Bool) (h : m = true → f = g) :
    (m && f) = (m && g) := by
  cases m with
  | false => rfl
  | true => exact h rfl

theorem threshold_triple (a b c : Bool)
    (hab : a = true → b = true) (hbc : b = true → c = true) :
    a = (b && !(Bool.xor a c)) := by
  cases a <;> cases b <;> cases c <;> simp_all

#print axioms phase_fusion
#print axioms paid_overlap
#print axioms exclusive_no_gain
#print axioms tensor_share
#print axioms cache_paid_overlap
#print axioms guarded_transfer
#print axioms threshold_triple
end JointPhaseFunctionalRank
