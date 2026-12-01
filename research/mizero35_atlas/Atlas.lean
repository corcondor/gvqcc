/-! Local algebra of transported binary fibers. Not a theorem of whole KMB reachability. -/
namespace TransportedAtlas
def bx (a b : Bool) : Bool := a != b
def enc (x p v : Bool) : Bool := bx x (p && v)
theorem chart_roundtrip (x p v : Bool) : enc (enc x p v) p v = x := by
  cases x <;> cases p <;> cases v <;> decide
theorem fiber_invariance (x p v a : Bool) :
    enc (bx x (v && a)) (bx p a) v = enc x p v := by
  cases x <;> cases p <;> cases v <;> cases a <;> decide
theorem observer_invariance (x a : Bool) :
    bx x (false && a) = x := by cases x <;> cases a <;> decide
theorem projected_cx (x y p vx vy : Bool) :
    enc (bx y x) p (bx vy vx) = bx (enc y p vy) (enc x p vx) := by
  cases x <;> cases y <;> cases p <;> cases vx <;> cases vy <;> decide
theorem projected_ccx_invariant_controls (x y z p v : Bool) :
    enc (bx z (x && y)) p v = bx (enc z p v) (x && y) := by
  cases x <;> cases y <;> cases z <;> cases p <;> cases v <;> decide
theorem projected_pivot_ccx (x y z p v : Bool) :
    enc z (bx p (x && y)) v = bx (enc z p v) (v && x && y) := by
  cases x <;> cases y <;> cases z <;> cases p <;> cases v <;> decide
theorem quadratic_derivative (x y u v : Bool) :
    bx ((bx x u) && (bx y v)) (x && y) =
      bx (bx (x && v) (y && u)) (u && v) := by
  cases x <;> cases y <;> cases u <;> cases v <;> decide
theorem unit_derivative_recovers (f a : Bool) (h : bx f a = false) : a = f := by
  cases a <;> cases f <;> simp [bx] at *
theorem phase_repayment (f m : Bool) : bx (m && f) (m && f) = false := by
  cases f <;> cases m <;> decide
#print axioms chart_roundtrip
#print axioms fiber_invariance
#print axioms observer_invariance
#print axioms projected_cx
#print axioms projected_ccx_invariant_controls
#print axioms projected_pivot_ccx
#print axioms quadratic_derivative
#print axioms unit_derivative_recovers
#print axioms phase_repayment
end TransportedAtlas
