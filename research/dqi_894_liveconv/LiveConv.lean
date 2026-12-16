import Lean
set_option autoImplicit false
namespace LiveConv
theorem pivot_restore {A : Type} (add : A → A → A) (scale unscale : A → A)
    (hadd : ∀ x y, add (add x y) y = x) (hscale : ∀ x, unscale (scale x) = x)
    (x y : A) : unscale (add (add (scale x) y) y) = x := by
  rw [hadd, hscale]

theorem eval_restore_cache {A B : Type} (eval undo : A → A) (cache : A → B)
    (h : ∀ x, undo (eval x) = x) (x : A) :
    (undo (eval x), cache x) = (x, cache (undo (eval x))) := by
  simp only [h]

theorem temp_restore (a t : Bool) : Bool.xor (Bool.xor t a) a = t := by
  cases a <;> cases t <;> decide

theorem accumulate (a b z : Bool) :
    Bool.xor z (a && b) = Bool.xor (a && b) z := by
  cases a <;> cases b <;> cases z <;> decide

theorem move_cache {A B : Type} (f : A → B) (x y : A) :
    ((y,x),f x).2 = f ((y,x),f x).1.2 := rfl

theorem frobenius_transport {A : Type} (s inv : A → A)
    (h : ∀ x, s (inv x) = inv (s x)) (x : A) :
    (s x, s (inv x)) = (s x, inv (s x)) := by rw [h]

theorem cache_start_saving : (87 - 71 : Nat) * 66 * 2 = 2112 := by decide
theorem width : (840 : Nat) + 12 + 18 + 12 + 12 = 894 := by decide
theorem dense34 : (248613 : Nat) - 2112 - 700 = 245801 := by decide
theorem dense33 : (252993 : Nat) - 2112 - 700 = 250181 := by decide
theorem dense30 : (268221 : Nat) - 2112 - 700 = 265409 := by decide
theorem dense26 : (299265 : Nat) - 2112 - 700 = 296453 := by decide
#print axioms pivot_restore
#print axioms eval_restore_cache
#print axioms temp_restore
#print axioms accumulate
#print axioms move_cache
#print axioms frobenius_transport
#print axioms cache_start_saving
#print axioms width
#print axioms dense34
#print axioms dense33
#print axioms dense30
#print axioms dense26
end LiveConv
