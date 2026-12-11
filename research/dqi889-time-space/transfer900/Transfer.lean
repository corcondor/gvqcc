namespace MeasurementTransfer

theorem writeback_difference (old y z : Bool) :
    ((y ^^ old) ^^ z) ^^ y = (old ^^ z) := by
  cases old <;> cases y <;> cases z <;> decide

theorem same_value_iff (old y z : Bool) :
    ((y ^^ old) ^^ z) = y ↔ old = z := by
  cases old <;> cases y <;> cases z <;> decide

theorem phase_difference (flag y z next coin : Bool) :
    ((coin && flag && (y ^^ next)) ^^ (coin && flag && (z ^^ next))) =
      (coin && flag && (y ^^ z)) := by
  cases flag <;> cases y <;> cases z <;> cases next <;> cases coin <;> decide

theorem same_phase_for_all_coins_iff (flag y z next : Bool) :
    (∀ coin, (coin && flag && (y ^^ next)) = (coin && flag && (z ^^ next))) ↔
      (flag && y) = (flag && z) := by
  cases flag with
  | false => simp
  | true =>
    constructor
    · intro equal
      have atTrue := equal true
      cases y <;> cases z <;> cases next <;> first | rfl | simp at atTrue
    · intro equal coin
      have yz : y = z := by simpa using equal
      rw [yz]

end MeasurementTransfer

#print axioms MeasurementTransfer.same_value_iff
#print axioms MeasurementTransfer.same_phase_for_all_coins_iff
