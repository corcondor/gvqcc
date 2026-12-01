import Std
namespace RootlessRolling

-- HMR reset of a pair adds m*a*b; its controlled CZ exactly cancels it.
theorem pair_debt (a b m ph : Bool) :
    ((ph ^^ (m && (a && b))) ^^ ((m && a) && b)) = ph := by
  cases a <;> cases b <;> cases m <;> cases ph <;> decide

-- If a pair was erased before the triple target, repay on original literals.
theorem triple_debt (a b c m ph : Bool) :
    ((ph ^^ (m && ((a && b) && c))) ^^ ((m && a) && b && c)) = ph := by
  cases a <;> cases b <;> cases c <;> cases m <;> cases ph <;> decide

theorem four_triples (a b c d e f g h i j k l w : Bool) :
    (((((a && b) && c) && ((d && e) && f)) &&
      (((g && h) && i) && ((j && k) && l))) && w) =
      (a && b && c && d && e && f && g && h && i && j && k && l && w) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases f <;>
    cases g <;> cases h <;> cases i <;> cases j <;> cases k <;> cases l <;>
    cases w <;> decide

theorem affine_pivot (a b s t : Bool) :
    (if s then b ^^ (a && t) else a ^^ (b && t)) =
      (if s then b ^^ (t && a) else a ^^ (t && b)) := by
  cases a <;> cases b <;> cases s <;> cases t <;> decide

theorem mask_two (a b u v : Bool) :
    (if u then (a ^^ (b && v)) else if v then b else false) =
      ((a && u) ^^ (b && v)) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

theorem affine_self_inverse (a b : Bool) : ((a ^^ b) ^^ b) = a := by
  cases a <;> cases b <;> decide

-- If H=G*J, every ghost root contributes zero (including repeats).
theorem ghost_zero {F : Type} (zero : F) (mul : F → F → F)
    (hz : ∀ x, mul zero x = zero) (G J : F → F) (r : F)
    (h : G r = zero) : mul (G r) (J r) = zero := by
  rw [h, hz]

def phaseSum {α : Type} (f : α → Bool) : List α → Bool
  | [] => false
  | x::xs => f x ^^ phaseSum f xs

theorem guarded_scan {α : Type} (f g : α → Bool) (xs : List α)
    (h : ∀ x ∈ xs, f x = g x) : phaseSum f xs = phaseSum g xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    have hx : f x = g x := h x (by simp)
    have ht : ∀ y ∈ xs, f y = g y := by
      intro y hy
      exact h y (by simp [hy])
    simp only [phaseSum, hx, ih ht]

-- Conservative arithmetic budget. Doubling costs avoids fractions.
theorem dense_budget :
    (4095 : Nat)*11 = 45045 ∧ 4095*(2*11+4)=2*53235 ∧
    4025*11=44275 ∧ 4025*13=52325 := by decide

theorem width_budget :
    (316118 : Nat)*900^2 < (316118+8050)*896^2 ∧
    (316118+2828)*896^2 < 316118*900^2 ∧
    316118*900^2 ≤ (316118+2829)*896^2 := by decide

#print axioms pair_debt
#print axioms triple_debt
#print axioms four_triples
#print axioms affine_pivot
#print axioms mask_two
#print axioms affine_self_inverse
#print axioms ghost_zero
#print axioms guarded_scan
#print axioms dense_budget
#print axioms width_budget
end RootlessRolling
