import Std

namespace ProjectiveBridge

variable {α : Type} (m : α → α → α) (one : α)
variable (assoc : ∀ a b c, m (m a b) c = m a (m b c))
variable (comm : ∀ a b, m a b = m b a)
variable (unit : ∀ a, m one a = a)
include assoc comm unit

-- Abstract multiplication in the quotient by the fixed reciprocal
-- annihilator, or scalar multiplication in the Forney root evaluation.
-- A common scale need not be known; the whole scaled denominator must
-- be a unit. This statement does not assert native wire liveness.
theorem recover_scaled (d u s n iv : α)
    (hn : n = m s (m d u)) (hi : m (m s d) iv = one) :
    m n iv = u := by
  rw [hn, ← assoc s d u]
  calc
    m (m (m s d) u) iv = m (m s d) (m u iv) := assoc (m s d) u iv
    _ = m (m s d) (m iv u) := congrArg (m (m s d)) (comm u iv)
    _ = m (m (m s d) iv) u := (assoc (m s d) iv u).symm
    _ = u := by rw [hi, unit]

-- Once multiplication by the reduced locator is a unit, the projected
-- numerator cannot have two different candidate residuals.
theorem projection_unique (d u v iv : α)
    (hi : m d iv = one) (h : m d u = m d v) : u = v := by
  have cancel (w : α) : m (m d w) iv = w := by
    calc
      m (m d w) iv = m d (m w iv) := assoc d w iv
      _ = m d (m iv w) := congrArg (m d) (comm w iv)
      _ = m (m d iv) w := (assoc d iv w).symm
      _ = w := by rw [hi, unit]
  exact (cancel u).symm.trans ((congrArg (fun x => m x iv) h).trans (cancel v))

#print axioms recover_scaled
#print axioms projection_unique
end ProjectiveBridge
