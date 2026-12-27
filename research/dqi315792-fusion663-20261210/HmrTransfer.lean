import Std

-- Conditional local identity only; no claim about reachability of the full decoder.
theorem hmr_transfer_phase (f y z z2 r : Bool)
    (h : (f && y) = (f && z)) :
    (r && (y ^^ y ^^ (f && (y ^^ z2)))) =
    (r && (((!f && z) ^^ z) ^^ (f && z2))) := by
  cases f <;> cases y <;> cases z <;> cases z2 <;> cases r <;> simp_all
