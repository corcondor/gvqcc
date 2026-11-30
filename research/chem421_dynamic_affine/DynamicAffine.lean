import Std

namespace DynamicAffine

-- Boolean update with an arbitrary, not necessarily linear, state difference.
theorem product_difference (x y dx dy : Bool) :
    ((x ^^ dx) && (y ^^ dy)) ^^ (x && y) =
      (((x && dy) ^^ (y && dx)) ^^ (dx && dy)) := by
  cases x <;> cases y <;> cases dx <;> cases dy <;> decide

theorem ccx_transport (x y t dx dy dt : Bool) :
    (((t ^^ dt) ^^ ((x ^^ dx) && (y ^^ dy))) ^^ (t ^^ (x && y))) =
      (dt ^^ (((x && dy) ^^ (y && dx)) ^^ (dx && dy))) := by
  cases x <;> cases y <;> cases t <;> cases dx <;> cases dy <;> cases dt <;> decide

theorem omitted_ccx (x y t dt : Bool) :
    ((t ^^ dt) ^^ (t ^^ (x && y))) = (dt ^^ (x && y)) := by
  cases x <;> cases y <;> cases t <;> cases dt <;> decide

theorem affine_transport (x y dx dy : Bool) :
    (((x ^^ dx) ^^ (y ^^ dy)) ^^ (x ^^ y)) = (dx ^^ dy) := by
  cases x <;> cases y <;> cases dx <;> cases dy <;> decide

theorem complement_product (a b u v : Bool) :
    ((a ^^ u) && (b ^^ v)) =
      (((a && b) ^^ (a && v)) ^^ ((u && b) ^^ (u && v))) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

theorem polar_basis (a b : Bool) :
    (a && b) = ((a && (a ^^ b)) ^^ a) := by
  cases a <;> cases b <;> decide

theorem pivot_shear (a b : Bool) : ((b ^^ a) ^^ a) = b := by
  cases a <;> cases b <;> decide

theorem product_phase (a b m : Bool) :
    (m && (a && b)) = ((m && a) && b) := by
  cases a <;> cases b <;> cases m <;> decide

theorem hmr_difference (f df m : Bool) :
    ((m && (f ^^ df)) ^^ (m && f)) = (m && df) := by
  cases f <;> cases df <;> cases m <;> decide

-- A redundant coordinate is measured via a zero scratch and a phase on its
-- retained representation. Coin identity is a premise.
theorem redundant_hmr (f m : Bool) :
    (false, m && f) = (false, ((m && false) ^^ (m && f))) := by
  cases f <;> cases m <;> decide

theorem phase_repay (old delta : Bool) :
    ((old ^^ delta) ^^ delta) = old := by
  cases old <;> cases delta <;> decide

theorem reentry {S H O : Type} (old new : S) (debt₀ debt₁ : Bool)
    (suffix : S → H → O × Bool) (h : H)
    (state_eq : new = old) (phase_eq : debt₁ = debt₀) :
    ((suffix new h).1, (suffix new h).2 ^^ debt₁) =
    ((suffix old h).1, (suffix old h).2 ^^ debt₀) := by
  rw [state_eq, phase_eq]

theorem cost_two_to_one (n : Nat) (h : 2 ≤ n) :
    n - 2 + 1 = n - 1 := by omega

#print axioms product_difference
#print axioms ccx_transport
#print axioms omitted_ccx
#print axioms affine_transport
#print axioms complement_product
#print axioms polar_basis
#print axioms pivot_shear
#print axioms product_phase
#print axioms hmr_difference
#print axioms redundant_hmr
#print axioms phase_repay
#print axioms reentry
#print axioms cost_two_to_one
end DynamicAffine
