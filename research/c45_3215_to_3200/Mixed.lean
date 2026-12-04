import Std

namespace C45

/-- Mixed finite difference of a scalar Boolean function on a two-by-two rectangle. -/
def mixed (d00 d10 d01 d11 : Bool) : Bool := d00 ^^ d10 ^^ d01 ^^ d11

/-- A product of split affine controls has two cross terms in its mixed difference.
    The anchor can be any low/high address pair in the care set. -/
theorem split_product (u₀ u₁ v₀ v₁ f₀ f₁ g₀ g₁ : Bool) :
    mixed ((u₀ ^^ f₀) && (v₀ ^^ g₀)) ((u₁ ^^ f₀) && (v₁ ^^ g₀))
          ((u₀ ^^ f₁) && (v₀ ^^ g₁)) ((u₁ ^^ f₁) && (v₁ ^^ g₁)) =
    (((u₁ ^^ u₀) && (g₁ ^^ g₀)) ^^ ((v₁ ^^ v₀) && (f₁ ^^ f₀))) := by
  cases u₀ <;> cases u₁ <;> cases v₀ <;> cases v₁ <;>
    cases f₀ <;> cases f₁ <;> cases g₀ <;> cases g₁ <;> rfl

/-- A pure low term and a pure high term contribute zero to the mixed columns. -/
theorem pure_part (l₀ l₁ h₀ h₁ : Bool) :
    mixed (l₀ ^^ h₀) (l₁ ^^ h₀) (l₀ ^^ h₁) (l₁ ^^ h₁) = false := by
  cases l₀ <;> cases l₁ <;> cases h₀ <;> cases h₁ <;> rfl

end C45
