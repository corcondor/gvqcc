import Std
namespace Exact38Guard

/-- After initial reserve admission, a further strict support improvement
covers at most one additional exceptional guard of weight 11. -/
theorem extension_guard_cost (n old new eOld eNew : Nat)
    (hOld : old ≤ n) (hNew : new ≤ n)
    (heOld : eOld ≤ 1) (heNew : eNew ≤ 1)
    (hGain : old + 1 ≤ new) :
    11 * (n-new) + 11 * eNew ≤ 11 * (n-old) + 11 * eOld := by
  omega

/-- The stronger original reserve still holds after any subsequent improvement. -/
theorem reserve_preserved (orig old new : Nat)
    (h : orig + 2 ≤ old) (hGain : old ≤ new) :
    orig + 2 ≤ new := by omega

#print axioms extension_guard_cost
#print axioms reserve_preserved
end Exact38Guard
