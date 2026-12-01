import Lean
set_option autoImplicit false
namespace NonlinearAtlas

-- A graph chart q_j + q_k = P of the other live coordinates.
theorem chart_exchange (a b p : Bool) (h : (a != b) = p) :
    (b != p) = a := by
  cases a <;> cases b <;> cases p <;> simp_all

-- A physical product and its affine control transformation.
theorem factored_product (a b c : Bool) :
    ((a && b) != (a && c)) = (a && (b != c)) := by
  cases a <;> cases b <;> cases c <;> decide

-- X-basis HMR of b instead of a, plus classical measurement-conditioned debt.
theorem hmr_exchange (a b p m : Bool) (h : (a != b) = p) :
    (m && a) = ((m && b) != (m && p)) := by
  cases a <;> cases b <;> cases p <;> cases m <;> simp_all

-- In the full-width fallback, a known zero physical line supplies the coin.
theorem hmr_zero_slot (a p m : Bool) (h : a = p) :
    (m && a) = ((m && false) != (m && p)) := by
  cases a <;> cases p <;> cases m <;> simp_all

-- Two quadratic debts are repaid by conditional CZs, not CCZ.
theorem hmr_two_products (a b l x y u v m : Bool)
    (h : (a != b) = ((l != (x && y)) != (u && v))) :
    (m && a) = ((((m && b) != (m && l)) != (m && x && y)) != (m && u && v)) := by
  cases a <;> cases b <;> cases l <;> cases x <;> cases y <;>
    cases u <;> cases v <;> cases m <;> simp_all

-- Multiplying a graph relation by another phase predicate.
theorem phase_substitution (a p r : Bool) (h : a = p) :
    (a && r) = (p && r) := by rw [h]

def fiberMap {A : Type} (tau : A → A) (p : A → Bool) (x : A) : A :=
  if p x then tau x else x

-- The affine block can be transported through a nonlinear graph chart
-- if its residual polynomial is invariant along the transported fiber.
theorem fiber_involution {A : Type} (tau : A → A) (p : A → Bool)
    (ht : ∀ x, tau (tau x) = x) (hp : ∀ x, p (tau x) = p x) (x : A) :
    fiberMap tau p (fiberMap tau p x) = x := by
  cases h : p x <;> simp [fiberMap, h, hp, ht]

#print axioms chart_exchange
#print axioms factored_product
#print axioms hmr_exchange
#print axioms hmr_zero_slot
#print axioms hmr_two_products
#print axioms phase_substitution
#print axioms fiber_involution
end NonlinearAtlas
