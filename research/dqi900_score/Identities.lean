import Init

theorem phase_pair (a b c : Bool) :
    ((a && b && c) ^^ (a && b && c)) = false := by
  cases a <;> cases b <;> cases c <;> decide

theorem shared_pair_phase (a b c d : Bool) :
    ((a && b && c) ^^ (a && b && d)) = (a && b && (c ^^ d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem controlled_xor_witness (g a b witness t : Bool)
    (h : witness = (g && a && b)) :
    (t ^^ (g && witness)) = (t ^^ (g && a && b)) := by
  subst witness
  cases g <;> cases a <;> cases b <;> cases t <;> decide

theorem equal_control (a : Bool) : (a && a) = a := by cases a <;> decide
theorem complement_control (a : Bool) : (a && !a) = false := by cases a <;> decide

#print axioms phase_pair
#print axioms shared_pair_phase
#print axioms controlled_xor_witness
#print axioms equal_control
#print axioms complement_control
