import Std

theorem rotation_inverse (j s : Fin 4095) :
    ((j.val + s.val) % 4095 + (4095 - s.val)) % 4095 = j.val := by
  have hJ := j.isLt
  have hS := s.isLt
  have noRemainder : j.val + s.val + (4095 - s.val) = j.val + 4095 := by omega
  calc
    _ = ((j.val + s.val) % 4095 + (4095 - s.val) % 4095) % 4095 := by
      rw [Nat.add_mod, Nat.mod_mod]
    _ = (j.val + s.val + (4095 - s.val)) % 4095 := (Nat.add_mod _ _ _).symm
    _ = j.val := by rw [noRemainder, Nat.add_mod_right, Nat.mod_eq_of_lt hJ]

theorem comparator_flag_step (a b carry : Bool) :
    (((carry ^^ a) && !(a ^^ b)) ^^ a) = (if a ^^ b then a else carry) := by
  cases a <;> cases b <;> cases carry <;> decide

theorem swap_by_difference (a b exchange : Bool) :
    let delta := a ^^ b
    let moved := a ^^ (exchange && delta)
    (moved, moved ^^ delta) = (if exchange then (b,a) else (a,b)) := by
  cases a <;> cases b <;> cases exchange <;> decide

#print axioms rotation_inverse
#print axioms comparator_flag_step
#print axioms swap_by_difference
