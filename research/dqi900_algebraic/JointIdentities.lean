import Init
set_option warningAsError true

-- A scalar coordinate of the vector-valued three-product contraction.
theorem joint_three_to_two (a b c w v : Bool) :
    (((a && b) && w) ^^ ((a && c) && v) ^^
      ((b && c) && (w ^^ v))) =
    (((b && (a ^^ c)) && w) ^^ ((c && (a ^^ b)) && v)) := by
  cases a <;> cases b <;> cases c <;> cases w <;> cases v <;> decide

theorem dirty_output_basis (dirty source product : Bool) :
    ((dirty ^^ source) ^^ (source ^^ product)) = (dirty ^^ product) := by
  cases dirty <;> cases source <;> cases product <;> decide

theorem retained_parity_restore (a b : Bool) : ((a ^^ b) ^^ b) = a := by
  cases a <;> cases b <;> decide

theorem quadratic_plane (a b : Bool) :
    (a && b) = ((a && (a ^^ b)) ^^ a) := by
  cases a <;> cases b <;> decide

#print axioms joint_three_to_two
#print axioms dirty_output_basis
#print axioms retained_parity_restore
#print axioms quadratic_plane
