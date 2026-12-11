/-
The coefficient-uniqueness obligation for the all-retain block's
triangular system. This theorem is about the abstract linear-system
boundary, not the BM implementation, the finite-field model, or emitted KMB.
-/
namespace DQIRetain

theorem triangular_prefix_unique
    {F : Type} (candidate reference : Nat → F)
    (pivot : Nat → F → F)
    (tail : (Nat → F) → Nat → F)
    (join : F → F → F)
    (pivot_injective : ∀ k x y, pivot k x = pivot k y → x = y)
    (right_cancel : ∀ x y t, join x t = join y t → x = y)
    (tail_local : ∀ k (u v : Nat → F),
      (∀ j, j < k → u j = v j) → tail u k = tail v k)
    (length : Nat)
    (same_rows : ∀ k, k < length →
      join (pivot k (candidate k)) (tail candidate k) =
      join (pivot k (reference k)) (tail reference k)) :
    ∀ k, k < length → candidate k = reference k := by
  intro k
  refine Nat.strongRecOn k ?_
  intro i previous hi
  have eqTail : tail candidate i = tail reference i :=
    tail_local i candidate reference (fun j hj => previous j hj (Nat.lt_trans hj hi))
  have eqRow := same_rows i hi
  rw [eqTail] at eqRow
  exact pivot_injective i _ _ (right_cancel _ _ _ eqRow)

#print axioms triangular_prefix_unique

end DQIRetain
