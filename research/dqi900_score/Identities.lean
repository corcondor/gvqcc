import Init
set_option warningAsError true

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

theorem boolean_distributive (a b c : Bool) :
    (a && (b ^^ c)) = ((a && b) ^^ (a && c)) := by
  cases a <;> cases b <;> cases c <;> decide

theorem expanded_product (a b : Bool) :
    ((a ^^ b) && b) = ((a && b) ^^ b) := by
  cases a <;> cases b <;> decide

theorem retained_product_phase (a b : Bool) :
    (a && b && (a && b)) = (a && b) := by
  cases a <;> cases b <;> decide

theorem guarded_phase_witness (g p : Bool) (h : (g && p) = p) :
    (g && p) = p := h

theorem hmr_product_phase (a b m : Bool) :
    ((m && (a && b)) ^^ (m && (a && b))) = false := by
  cases a <;> cases b <;> cases m <;> decide

theorem product_orbit (a b : Bool) :
    (a && b) = (a && (a ^^ b ^^ true)) := by
  cases a <;> cases b <;> decide

theorem guarded_product_erased (g a b t : Bool)
    (h : (g && t) = (g && a && b)) :
    (g && (t ^^ (a && b))) = false := by
  cases g <;> cases a <;> cases b <;> cases t <;> revert h <;> decide

#print axioms phase_pair
#print axioms shared_pair_phase
#print axioms controlled_xor_witness
#print axioms equal_control
#print axioms complement_control
#print axioms boolean_distributive
#print axioms expanded_product
#print axioms retained_product_phase
#print axioms guarded_phase_witness
#print axioms hmr_product_phase
#print axioms guarded_product_erased
#print axioms product_orbit
