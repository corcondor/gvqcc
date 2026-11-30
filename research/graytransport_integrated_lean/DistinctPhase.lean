import Std

namespace DistinctPhase

theorem temporal_phase_bridge (a b c t m : Bool) :
    Bool.xor (m && t && c) (m && (Bool.xor t (a && b)) && c) =
    (m && a && b && c) := by
  cases a <;> cases b <;> cases c <;> cases t <;> cases m <;> decide

theorem shared_factor_phase (a b x y m n : Bool) :
    Bool.xor (a && b && m && x) (a && b && n && y) =
    (a && b && Bool.xor (m && x) (n && y)) := by
  cases a <;> cases b <;> cases x <;> cases y <;> cases m <;> cases n <;> decide

theorem nested_free_debt (x y z : Bool) (hxy : (x && y) = x)
    (hyz : (y && z) = y) :
    x = Bool.xor y (y && Bool.xor x z) := by
  cases x <;> cases y <;> cases z <;> simp_all

end DistinctPhase
#print axioms DistinctPhase.temporal_phase_bridge
#print axioms DistinctPhase.shared_factor_phase
#print axioms DistinctPhase.nested_free_debt
