namespace CorrectedTransfer

theorem consume_eq (f z x dst : Bool) (reachable : x = ((!f) && z)) :
    (dst ^^ ((!f) && z)) = (dst ^^ x) := by rw [reachable]

theorem moved_phase (f y z zAfter r : Bool)
    (reachable : (f && y) = (f && z)) :
    (r && ((((!f) && z) ^^ z) ^^ (f && zAfter))) =
      (r && (f && (y ^^ zAfter))) := by
  cases f <;> cases y <;> cases z <;> cases zAfter <;> cases r <;> first | rfl | cases reachable

theorem wrong_control_counterexample :
    (true && ((((!false) && false) ^^ true) ^^ (false && false))) !=
      (true && (false && (true ^^ false))) := by decide

end CorrectedTransfer
