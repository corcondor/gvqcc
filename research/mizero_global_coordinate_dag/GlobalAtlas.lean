/-! Local semantics of direct coordinate-chart handoffs. Reachability of a
sample-discovered relation is not established by these identities. -/
namespace GlobalCoordinateDAG
def bx (a b : Bool) : Bool := a != b
def chart (retained tail : Bool) : Bool := bx retained tail
def qtail (l a b : Bool) : Bool := bx l (a && b)
theorem exchange_inverse (a g : Bool) : chart (chart a g) g = a := by
  cases a <;> cases g <;> decide
theorem compose_exchange (a g h : Bool) :
    chart (chart a g) h = chart a (bx g h) := by
  cases a <;> cases g <;> cases h <;> decide
theorem quadratic_exchange_inverse (a l u v : Bool) :
    chart (chart a (qtail l u v)) (qtail l u v) = a := by
  cases a <;> cases l <;> cases u <;> cases v <;> decide
theorem phase_observer (a g m : Bool) :
    (m && chart (chart a g) g) = (m && a) := by
  cases a <;> cases g <;> cases m <;> decide
theorem virtual_target (x y missing : Bool) :
    ((x, y, bx missing (x && y))).1 = x := by
  cases x <;> cases y <;> cases missing <;> decide
theorem virtual_target_second (x y missing : Bool) :
    ((x, y, bx missing (x && y))).2.1 = y := by
  cases x <;> cases y <;> cases missing <;> decide
theorem measurement_gauge_phase (f raw desired : Bool) :
    bx (raw && f) (bx raw desired && f) = (desired && f) := by
  cases f <;> cases raw <;> cases desired <;> decide
theorem guarded_affine_handoff (a g b : Bool) :
    chart (chart a (g && b)) (g && b) = a := by
  cases a <;> cases g <;> cases b <;> decide
#print axioms exchange_inverse
#print axioms compose_exchange
#print axioms quadratic_exchange_inverse
#print axioms phase_observer
#print axioms virtual_target
#print axioms virtual_target_second
#print axioms measurement_gauge_phase
#print axioms guarded_affine_handoff
end GlobalCoordinateDAG
