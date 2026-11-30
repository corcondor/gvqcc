import Init

namespace DirectedPhaseClosure

def phase (m x : Bool) : Bool := m && x

theorem phase_affine_change (m x l : Bool) :
    phase m (Bool.xor x l) =
      Bool.xor (phase m x) (phase m l) := by
  cases m <;> cases x <;> cases l <;> decide

theorem dirty_carrier_echo (d p l : Bool) :
    Bool.xor ((Bool.xor d p) && l) (d && l) = (p && l) := by
  cases d <;> cases p <;> cases l <;> decide

theorem hmr_quadratic_clear (m a b l : Bool) :
    Bool.xor (phase m (Bool.xor (a && b) l))
      (Bool.xor (phase m (a && b)) (phase m l)) = false := by
  cases m <;> cases a <;> cases b <;> cases l <;> decide

theorem hmr_two_cubic_clear (m a b c d e f l : Bool) :
    Bool.xor (phase m (Bool.xor (Bool.xor ((a && b) && c) ((d && e) && f)) l))
      (Bool.xor (phase m ((a && b) && c))
        (Bool.xor (phase m ((d && e) && f)) (phase m l))) = false := by
  cases m <;> cases a <;> cases b <;> cases c <;> cases d <;>
    cases e <;> cases f <;> cases l <;> decide

theorem shared_debt (p a b m n : Bool) :
    Bool.xor (phase m (p && a)) (phase n (p && b)) =
      (p && Bool.xor (m && a) (n && b)) := by
  cases p <;> cases a <;> cases b <;> cases m <;> cases n <;> decide

-- f_i <= f_j <= f_k. Encode the four legal levels by (f_j, f_i xor f_k).
theorem nested_flag_decode (a b c : Bool)
    (hab : (a && b) = a) (hbc : (b && c) = b) :
    c = Bool.xor b (Bool.xor (Bool.xor a c) (b && Bool.xor a c)) := by
  cases a <;> cases b <;> cases c <;> simp_all [Bool.xor]

theorem quotient_pair_law (a b q : Bool) :
    Bool.xor (Bool.xor a q) (Bool.xor b q) = Bool.xor a b := by
  cases a <;> cases b <;> cases q <;> decide

end DirectedPhaseClosure

#print axioms DirectedPhaseClosure.phase_affine_change
#print axioms DirectedPhaseClosure.dirty_carrier_echo
#print axioms DirectedPhaseClosure.hmr_quadratic_clear
#print axioms DirectedPhaseClosure.hmr_two_cubic_clear
#print axioms DirectedPhaseClosure.shared_debt
#print axioms DirectedPhaseClosure.nested_flag_decode
#print axioms DirectedPhaseClosure.quotient_pair_law
