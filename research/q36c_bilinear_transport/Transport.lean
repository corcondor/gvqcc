import Std
set_option autoImplicit false
namespace TransportedRankOne
def x (a b : Bool) : Bool := Bool.xor a b
-- Transport of the state difference through a linear CNOT layer.
theorem cx_transport (a b p dA dB : Bool) :
  x (x b (p && dB)) (x a (p && dA)) =
    x (x b a) (p && x dA dB) := by
  cases a <;> cases b <;> cases p <;> cases dA <;> cases dB <;> decide
-- If the moved data product differs by an affine term, the shared quadratic
-- update acts in the sum of the transported output directions.
theorem vector_share (t p l d e : Bool) :
  x (x t (d && x p l)) (e && p) =
    x (x t (x d e && p)) (d && l) := by
  cases t <;> cases p <;> cases l <;> cases d <;> cases e <;> decide
-- Fanout conjugation works with arbitrary dirty targets.
theorem dirty_fanout (t u p : Bool) :
  x (x u t) (x t p) = x u p := by
  cases t <;> cases u <;> cases p <;> decide
theorem common_line (a b c : Bool) :
  x (a && b) (a && c) = a && x b c := by
  cases a <;> cases b <;> cases c <;> decide
theorem change_chart (a b : Bool) :
  (b && x a b) = x (a && b) b := by
  cases a <;> cases b <;> decide
theorem phase_echo (p t z : Bool) :
  x (t && z) (x t p && z) = p && z := by
  cases p <;> cases t <;> cases z <;> decide
theorem guarded_data_phase (g t a b z : Bool) :
  x (g && t && z) (g && x t (g && a && b) && z) =
    (g && a && b && z) := by
  cases g <;> cases t <;> cases a <;> cases b <;> cases z <;> decide
#print axioms cx_transport
#print axioms vector_share
#print axioms dirty_fanout
#print axioms common_line
#print axioms change_chart
#print axioms phase_echo
#print axioms guarded_data_phase
end TransportedRankOne
