import Std
namespace QV2.MeasurementFrontier
def bx := Bool.xor
-- Physical order (t,a,b). Parent applies t ^= a*b, then affine
-- transform (u,a,b) -> (u+a+1,u,b), then measures all three.
def parentPhase (t a b m0 m1 m2 : Bool) : Bool :=
  let u := bx t (a && b)
  bx (bx (m0 && bx (bx u a) true) (m1 && u)) (m2 && b)

-- Child measures t first, pays its CZ debt, then measures a,b.
-- The original classical destinations receive (n1,n0+n1,n2).
def childPhase (t a b n0 n1 n2 : Bool) : Bool :=
  bx (bx (bx (bx (n0 && t) (n1 && a)) (n2 && b)) (n0 && (a && b))) n1

theorem physical_phase_identity (t a b n0 n1 n2 : Bool) :
    parentPhase t a b n1 (bx n0 n1) n2 =
      childPhase t a b n0 n1 n2 := by
  cases t <;> cases a <;> cases b <;>
    cases n0 <;> cases n1 <;> cases n2 <;> decide

def toOld (n : Bool × Bool × Bool) : Bool × Bool × Bool :=
  (n.2.1, bx n.1 n.2.1, n.2.2)
def toNew (m : Bool × Bool × Bool) : Bool × Bool × Bool :=
  (bx m.1 m.2.1, m.1, m.2.2)

theorem coin_bijection_left (a b c : Bool) :
    toOld (toNew (a,b,c)) = (a,b,c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem coin_bijection_right (a b c : Bool) :
    toNew (toOld (a,b,c)) = (a,b,c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem guarded_phase_identity (t a b n0 n1 n2 enabled : Bool) :
    (enabled && parentPhase t a b n1 (bx n0 n1) n2) =
      (enabled && childPhase t a b n0 n1 n2) := by
  rw [physical_phase_identity]

#print axioms physical_phase_identity
#print axioms coin_bijection_left
#print axioms coin_bijection_right
#print axioms guarded_phase_identity
end QV2.MeasurementFrontier
