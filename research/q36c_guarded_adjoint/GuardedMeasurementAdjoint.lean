namespace GuardedMeasurementAdjoint

def bx (a b : Bool) : Bool := xor a b

-- The first nonlinear update reaches the measured wire through an affine map.
-- The second update may be under a distinct, possibly overlapping guard.
theorem guardedParity (m p c g h a b d e : Bool) :
    (m && bx (bx p (c && g && a && b)) (h && d && e)) =
      bx (bx (m && p) (m && c && g && a && b)) (m && h && d && e) := by
  cases m <;> cases p <;> cases c <;> cases g <;> cases h <;>
    cases a <;> cases b <;> cases d <;> cases e <;> decide

-- An intervening diagonal quadratic on two wires contributes this residual.
-- The update can flip either or both wires through affine fanout.
theorem quadraticDifference (u v s t f : Bool) :
    bx ((bx u (s && f)) && (bx v (t && f))) (u && v) =
      (f && bx (bx (s && v) (t && u)) (s && t)) := by
  cases u <;> cases v <;> cases s <;> cases t <;> cases f <;> decide

-- A guarded nonlinear effect surviving on any output wire is observable.
theorem survivingDifference (q f : Bool) (active : f = true) : bx q f ≠ q := by
  subst f
  cases q <;> decide

#print axioms guardedParity
#print axioms quadraticDifference
#print axioms survivingDifference

end GuardedMeasurementAdjoint
