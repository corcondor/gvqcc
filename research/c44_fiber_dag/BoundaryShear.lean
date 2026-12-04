-- Local algebraic lemma only; does not certify the entire serialized KMB.
-- A control c computed from unchanged coordinates remains unchanged.
namespace C44BoundaryShear

def shear (c t : Bool) : Bool := Bool.xor c t

theorem shear_involution (c t : Bool) :
    shear c (shear c t) = t := by
  cases c <;> cases t <;> rfl

theorem shear_transport (c t delta : Bool) :
    shear c (Bool.xor (shear c t) delta) = Bool.xor t delta := by
  cases c <;> cases t <;> cases delta <;> rfl

end C44BoundaryShear
