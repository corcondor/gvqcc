import Std
set_option warningAsError true
namespace ContinuantLoop
theorem inverse_cancel {α : Type} (f g : α → α)
    (h : ∀ x, g (f x) = x) (x : α) : g (f x) = x := h x
theorem inverse_across_commute {α : Type} (f g h : α → α)
    (hi : ∀ x, g (f x) = x) (hc : ∀ x, h (f x) = f (h x))
    (x : α) : g (h (f x)) = h x := by
  rw [hc, hi]
theorem commute_composition {α : Type} (f h k : α → α)
    (hh : ∀ x, h (f x) = f (h x)) (hk : ∀ x, k (f x) = f (k x))
    (x : α) : k (h (f x)) = f (k (h x)) := by
  rw [hh, hk]
theorem disjoint_coordinates {α β : Type} (f : α → α) (g : β → β)
    (x : α) (y : β) : (f x,g y) = (f x,g y) := rfl
theorem xor_update_inverse (x p : Bool) : ((x != p) != p) = x := by
  cases x <;> cases p <;> decide
theorem xor_updates_commute (x p q : Bool) :
    ((x != p) != q) = ((x != q) != p) := by
  cases x <;> cases p <;> cases q <;> decide
theorem nested_four {α : Type} (a b c d ai bi ci di : α → α)
    (ha : ∀ x, ai (a x) = x) (hb : ∀ x, bi (b x) = x)
    (hc : ∀ x, ci (c x) = x) (hd : ∀ x, di (d x) = x)
    (x : α) : ai (bi (ci (di (d (c (b (a x))))))) = x := by
  rw [hd, hc, hb, ha]
theorem paid_per_converter : (2 * (5 + 17)) * 42 = (1848 : Nat) := by decide
theorem full_paid : 2 * (2 * (5 + 17)) * 42 = (3696 : Nat) := by decide
theorem full_static : (228237 : Nat) - 3696 = 224541 := by decide
theorem dense_mean : (227537 : Nat) - 3696 = 223841 := by decide
#print axioms inverse_cancel
#print axioms inverse_across_commute
#print axioms commute_composition
#print axioms disjoint_coordinates
#print axioms xor_update_inverse
#print axioms xor_updates_commute
#print axioms nested_four
#print axioms paid_per_converter
#print axioms full_paid
#print axioms full_static
#print axioms dense_mean
end ContinuantLoop
