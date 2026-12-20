import Mathlib.GroupTheory.Perm.Fin
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/-! The two-port identity for Wang's parity gadgets. We write `r = n + 2` and
number the ports `0, 1`. In `pinned_sq`, the factorial counts assignments of
colors to the remaining terminals before passage to the coefficient ring.

`kernel_identity` specializes this count to products over permutation classes.
For the length-two path construction use `L = center h (pathWeight h A)`;
`X` and `Y` omit terminal activities. For fewer than `r` colors, agreement
holds pointwise even before multiplying by any terminal weights. -/

namespace NCV.KernelVIII
open Equiv Finset
variable {R : Type*} [CommRing R] {n r s : ℕ}

/-- Sum over terminal assignments with both ports pinned. -/
def pinned (F : (Fin (n + 2) → Fin s) → R) (i j : Fin s) : R :=
  ∑ z, if z 0 = i ∧ z 1 = j then F z else 0

/-- Sum a constant over permutations with two images prescribed. -/
theorem perm_pinned (i j : Fin (n + 2)) (c : R) :
    (∑ σ : Perm (Fin (n + 2)), if σ 0 = i ∧ σ 1 = j then c else 0) =
    if i = j then 0 else (n.factorial : R) * c := by
  rw [← Perm.decomposeFin.symm.sum_comp, Fintype.sum_prod_type]
  rw [sum_eq_single_of_mem i (mem_univ _)]
  · simp only [Perm.decomposeFin_symm_apply_zero, true_and,
      Perm.decomposeFin_symm_apply_one, swap_apply_eq_iff]
    rw [← Perm.decomposeFin.symm.sum_comp, Fintype.sum_prod_type]
    by_cases hij : i = j
    · subst j
      simp
    · have h : swap 0 i j ≠ 0 := by simp [swap_apply_eq_iff, Ne.symm hij]
      obtain ⟨a, ha⟩ := Fin.exists_succ_eq.mpr h
      simp [← ha, hij, Fintype.card_perm, nsmul_eq_mul]
  · intro k _ hk
    simp [hk]

/-- The squared difference has exactly the stated off-diagonal kernel if it
vanishes on repeated colors and equals `D²` on permutations. -/
theorem pinned_sq (U V : (Fin (n + 2) → Fin (n + 2)) → R) (D : R)
    (hzero : ∀ z, ¬Function.Injective z → U z - V z = 0)
    (hperm : ∀ σ : Perm (Fin (n + 2)), U σ - V σ = D ∨ U σ - V σ = -D)
    (i j : Fin (n + 2)) :
    pinned (fun z => (U z - V z)^2) i j =
    if i = j then 0 else (n.factorial : R) * D^2 := by
  rw [← perm_pinned, pinned]
  symm
  refine Fintype.sum_of_injective (fun σ : Perm (Fin (n + 2)) => ⇑σ)
    (fun _ _ h => Equiv.ext (congrFun h)) _ _ ?_ ?_
  · intro z hz
    have hn : ¬Function.Injective z := fun h =>
      hz ⟨Equiv.ofBijective z (Finite.injective_iff_bijective.mp h), rfl⟩
    simp [hzero z hn]
  · intro σ
    rcases hperm σ with h | h <;> simp [h]

/-- `L` is the contribution of a single center, as a function of the ordered
terminal colors. Multiply over all centers of the prescribed parity. -/
def parity (L : (Fin r → Fin s) → R) (ε : ℤˣ) (z : Fin r → Fin s) : R :=
  ∏ σ : Perm (Fin r), if Perm.sign σ = ε then L (z ∘ σ) else 1

/-- A transposition of terminal indices exchanges the two conditional functions. -/
theorem parity_swap (L : (Fin r → Fin s) → R) (ε : ℤˣ) (z : Fin r → Fin s)
    {a b : Fin r} (hab : a ≠ b) : parity L ε (z ∘ swap a b) = parity L (-ε) z := by
  unfold parity
  refine Fintype.prod_equiv (Equiv.mulLeft (swap a b)) _ _ fun σ => ?_
  change _ = if Perm.sign (swap a b * σ) = -ε then L (z ∘ (swap a b * σ : Perm _)) else 1
  simp [Perm.sign_swap hab, Perm.coe_mul, Function.comp_assoc]

theorem parity_eq_of_collision (L : (Fin r → Fin s) → R) (z : Fin r → Fin s)
    (hz : ¬Function.Injective z) : parity L 1 z = parity L (-1) z := by
  obtain ⟨a, b, he, hn⟩ := Function.not_injective_iff.mp hz
  have hz' : z ∘ swap a b = z := by
    funext x
    by_cases ha : x = a
    · simp [ha, he]
    by_cases hb : x = b
    · simp [hb, he]
    simp [swap_apply_of_ne_of_ne ha hb]
  simpa only [hz'] using parity_swap L 1 z hn

/-- Strictly below the terminal count even and odd gadgets coincide pointwise. -/
theorem parity_eq_of_lt (L : (Fin r → Fin s) → R) (hs : s < r) :
    parity L 1 = parity L (-1) := by
  funext z
  apply parity_eq_of_collision
  intro h
  exact (Nat.not_le.mpr hs) (by simpa using Fintype.card_le_of_injective z h)

/-- On permutations, the difference is determined up to sign by the identity. -/
theorem parity_pm (L : (Fin r → Fin r) → R) (σ : Perm (Fin r)) :
    parity L 1 σ - parity L (-1) σ = parity L 1 id - parity L (-1) id ∨
    parity L 1 σ - parity L (-1) σ = -(parity L 1 id - parity L (-1) id) := by
  induction σ using Perm.swap_induction_on' with
  | one => exact Or.inl rfl
  | mul_swap σ a b hab ih =>
    rw [Perm.coe_mul, parity_swap L 1 σ hab, parity_swap L (-1) σ hab, neg_neg,
      ← neg_sub (parity L 1 σ)]
    rcases ih with h | h
    · exact Or.inr (congrArg Neg.neg h)
    · exact Or.inl (by rw [h, neg_neg])

/-- Swap the ports by reindexing the sum over colorings. -/
theorem pinned_swap (F : (Fin (n + 2) → Fin s) → R) (i j : Fin s) :
    pinned F j i = pinned (fun z => F (z ∘ swap 0 1)) i j := by
  symm
  unfold pinned
  refine Fintype.sum_equiv ((swap 0 1).arrowCongr (Equiv.refl _)) _ _ fun z => ?_
  change _ = if z (swap 0 1 0) = j ∧ z (swap 0 1 1) = i then F (z ∘ swap 0 1) else 0
  simp only [swap_apply_left, swap_apply_right, and_comm]

/-- Two equal positive-parity copies, with two terminals exposed. -/
def X (L : (Fin (n + 2) → Fin s) → R) : Fin s → Fin s → R :=
  pinned (fun z => (parity L 1 z)^2)

/-- Opposite-parity copies, with the same two terminals exposed. -/
def Y (L : (Fin (n + 2) → Fin s) → R) : Fin s → Fin s → R :=
  pinned (fun z => parity L 1 z * parity L (-1) z)

theorem Y_symm (L : (Fin (n + 2) → Fin s) → R) (i j : Fin s) : Y L j i = Y L i j := by
  unfold Y
  rw [pinned_swap]
  simp only [parity_swap L _ _ Fin.zero_ne_one, neg_neg, mul_comm]

theorem X_eq_Y_of_lt (L : (Fin (n + 2) → Fin s) → R) (hs : s < n + 2) : X L = Y L := by
  simp only [X, Y, parity_eq_of_lt L hs, sq]

/-- The symmetrized two-port difference at the first separating number of states. -/
theorem kernel_identity (L : (Fin (n + 2) → Fin (n + 2)) → R) (i j : Fin (n + 2)) :
    X L i j + X L j i - 2 * Y L i j =
    if i = j then 0 else (n.factorial : R) * (parity L 1 id - parity L (-1) id)^2 := by
  rw [← pinned_sq (parity L 1) (parity L (-1)) _
    (fun z hz => sub_eq_zero.mpr (parity_eq_of_collision L z hz)) (parity_pm L)]
  unfold X Y
  rw [pinned_swap _ i j]
  simp only [parity_swap L 1 _ Fin.zero_ne_one, pinned, mul_sum,
    ← sum_add_distrib, ← sum_sub_distrib]
  refine sum_congr rfl fun z _ => ?_
  split <;> ring

/-- If the center contribution is invariant under renaming colors, so are the
products. For injective assignments a swap of ports is such a renaming. -/
theorem parity_eq_of_invariant (L : (Fin (n + 2) → Fin s) → R)
    (hL : ∀ (τ : Perm (Fin s)) z, L (τ ∘ z) = L z) : parity L 1 = parity L (-1) := by
  funext z
  by_cases hz : Function.Injective z
  · rw [← parity_swap L 1 z Fin.zero_ne_one]
    have h : z ∘ swap 0 1 = swap (z 0) (z 1) ∘ z := funext (hz.map_swap 0 1)
    simp only [h, parity, Function.comp_assoc, hL]
  · exact parity_eq_of_collision L z hz

/-- One center after summing over its color. The effective weight `M` already
includes the sum over internal colors of one two-edge path. -/
def center (h : Fin s → R) (M : Fin s → Fin s → R) (z : Fin r → Fin s) : R :=
  ∑ c, h c * ∏ a, M c (z a) ^ (a.val + 1)

def pathWeight (h : Fin s → R) (A : Fin s → Fin s → R) (c b : Fin s) : R :=
  ∑ u, A c u * h u * A u b

/-- The interaction `J + v I`. -/
def potts (v : R) (a b : Fin s) : R := 1 + if a = b then v else 0

theorem potts_invariant (v : R) (τ : Perm (Fin s)) (z : Fin r → Fin s) :
    center 1 (pathWeight 1 (potts v)) (τ ∘ z) = center 1 (pathWeight 1 (potts v)) z := by
  have h (c b : Fin s) : pathWeight 1 (potts v) (τ c) (τ b) = pathWeight 1 (potts v) c b := by
    symm
    unfold pathWeight
    refine Fintype.sum_equiv τ _ _ fun u => ?_
    simp [potts]
  symm
  unfold center
  refine Fintype.sum_equiv τ _ _ fun c => ?_
  simp [h]

/-- At unit activities and a Potts interaction there is no separation, at any
state number. This is pointwise in the terminal assignment, before gluing. -/
theorem parity_eq_potts (v : R) :
    parity (r := n + 2) (s := s) (center 1 (pathWeight 1 (potts v))) 1 =
    parity (center 1 (pathWeight 1 (potts v))) (-1) :=
  parity_eq_of_invariant _ (potts_invariant v)

theorem X_eq_Y_potts (v : R) :
    X (n := n) (s := s) (center 1 (pathWeight 1 (potts v))) =
    Y (n := n) (center 1 (pathWeight 1 (potts v))) := by
  simp only [X, Y, parity_eq_potts, sq]

/-- Opposite parities together supply exactly one factor per permutation. -/
theorem parity_mul (L : (Fin r → Fin s) → R) (z : Fin r → Fin s) :
    parity L 1 z * parity L (-1) z = ∏ σ : Perm (Fin r), L (z ∘ σ) := by
  unfold parity
  rw [← prod_mul_distrib]
  refine prod_congr rfl fun σ _ => ?_
  rcases Int.units_eq_one_or (Perm.sign σ) with h | h <;>
    simp [h, show (1 : ℤˣ) ≠ -1 by decide, show (-1 : ℤˣ) ≠ 1 by decide]

/-- Diagonal edge interaction. -/
def diag (d : Fin s → R) (a b : Fin s) : R := if a = b then d a else 0

theorem pathWeight_diag (d : Fin s → R) :
    pathWeight 1 (diag d) = diag (fun i => d i ^ 2) := by
  funext a b
  by_cases h : a = b <;> simp [pathWeight, diag, ite_mul, mul_ite, sq, h]

private theorem center_diag_zero (d : Fin s → R) (z : Fin (n + 2) → Fin s)
    (hz : z ≠ fun _ => z 0) : center 1 (diag d) z = 0 := by
  unfold center
  refine sum_eq_zero fun c _ => ?_
  have h : ∃ a, c ≠ z a := by
    by_contra! he
    exact hz (funext fun a => (he a).symm.trans (he 0))
  obtain ⟨a, ha⟩ := h
  rw [Pi.one_apply, one_mul]
  exact prod_eq_zero (mem_univ a) (by simp [diag, ha])

private theorem center_diag_const (d : Fin s → R) (i : Fin s) :
    center 1 (diag d) (fun _ : Fin (n + 2) => i) = d i ^ (∑ a : Fin (n + 2), (a.val + 1)) := by
  unfold center
  rw [sum_eq_single_of_mem i (mem_univ i)]
  · simp [diag, prod_pow_eq_pow_sum]
  · intro c _ hc
    rw [Pi.one_apply, one_mul]
    exact prod_eq_zero (mem_univ 0) (by simp [diag, hc])

/-- Diagonal limit of the two-port kernels. The only surviving assignments are
monochromatic. Each center contributes `1 + ⋯ + r` paths, each with two edges. -/
theorem diagonal_kernels (d : Fin s → R) (i j : Fin s) :
    let L := center (r := n + 2) 1 (pathWeight 1 (diag d))
    X L i j = Y L i j ∧ Y L i j =
      if i = j then ((d i ^ 2) ^ (∑ a : Fin (n + 2), (a.val + 1))) ^ (n + 2).factorial
      else 0 := by
  rw [pathWeight_diag]
  intro L
  have hzero (z : Fin (n + 2) → Fin s) (hz : z ≠ fun _ => z 0) : parity L 1 z = 0 := by
    unfold parity
    refine prod_eq_zero (mem_univ (1 : Perm (Fin (n + 2)))) ?_
    simpa using center_diag_zero (fun a => d a ^ 2) z hz
  constructor
  · unfold X Y
    congr 1
    funext z
    by_cases hz : z = fun _ => z 0
    · have h : ¬Function.Injective z := fun h => Fin.zero_ne_one (h (congrFun hz 1).symm)
      rw [parity_eq_of_collision L z h, sq]
    · simp [hzero z hz]
  · unfold Y pinned
    rw [sum_eq_single_of_mem (fun _ => i) (mem_univ _)]
    · simp only [true_and, parity_mul]
      have hc (σ : Perm (Fin (n + 2))) : L ((fun _ => i) ∘ σ) =
          (d i ^ 2) ^ (∑ a : Fin (n + 2), (a.val + 1)) :=
        center_diag_const (fun a => d a ^ 2) i
      simp [hc, Fintype.card_perm]
    · intro z _ hz
      split
      · next h =>
          have hn : z ≠ fun _ => z 0 := fun e => hz (e.trans (by rw [h.1]))
          simp only [hzero z hn, zero_mul]
      · rfl

/-- Obstruction to a common positive right eigenvector of `X`, its transpose,
and `Y`. In fact it suffices for the coordinates to have nonzero sum. When the
parity difference is nonzero such a vector forces all row sums of `Y` to agree. -/
theorem common_eigenvector [IsDomain R] [CharZero R]
    (L : (Fin (n + 2) → Fin (n + 2)) → R) (hD : parity L 1 id ≠ parity L (-1) id)
    (x : Fin (n + 2) → R) (hx : ∑ j, x j ≠ 0) (a b c : R)
    (ha : ∀ i, ∑ j, X L i j * x j = a * x i)
    (hb : ∀ i, ∑ j, X L j i * x j = b * x i)
    (hc : ∀ i, ∑ j, Y L i j * x j = c * x i) :
    (∀ i j, x i = x j) ∧ ∀ i, ∑ j, Y L i j = c := by
  let k := (n.factorial : R) * (parity L 1 id - parity L (-1) id)^2
  have hk : k ≠ 0 := mul_ne_zero (Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero n))
    (pow_ne_zero _ (sub_ne_zero.mpr hD))
  have he (i : Fin (n + 2)) : (a + b - 2 * c + k) * x i = k * ∑ j, x j := by
    have ht (j : Fin (n + 2)) : X L i j * x j + X L j i * x j - 2 * (Y L i j * x j) +
        (if i = j then k * x j else 0) = k * x j := by
      rw [← mul_assoc, ← add_mul, ← sub_mul, kernel_identity]
      by_cases hij : i = j <;> simp [hij, k]
    have h := Fintype.sum_congr _ _ ht
    rw [sum_add_distrib, sum_sub_distrib, sum_add_distrib, ← mul_sum, ha, hb, hc,
      Fintype.sum_ite_eq, ← mul_sum] at h
    rw [← h]
    ring
  have hm (i : Fin (n + 2)) : (a + b - 2 * c + k) * x i ≠ 0 := by
    rw [he]
    exact mul_ne_zero hk hx
  have hconst (i j : Fin (n + 2)) : x i = x j :=
    mul_left_cancel₀ (left_ne_zero_of_mul (hm i)) ((he i).trans (he j).symm)
  refine ⟨hconst, fun i => mul_right_cancel₀ (right_ne_zero_of_mul (hm i)) ?_⟩
  rw [sum_mul, ← hc]
  exact sum_congr rfl fun j _ => congrArg (Y L i j * ·) (hconst i j)

section Positive
variable [LinearOrder R] [IsStrictOrderedRing R]

private theorem pinned_pos (F : (Fin (n + 2) → Fin s) → R) (hF : ∀ z, 0 < F z)
    (i j : Fin s) : 0 < pinned F i j := by
  unfold pinned
  refine sum_pos' (fun z _ => ?_) ⟨fun a => if a = 0 then i else j, mem_univ _, ?_⟩
  · split
    · exact (hF z).le
    · exact le_rfl
  · simpa using hF (fun a => if a = 0 then i else j)

/-- Positive edge weights and positive activities give entrywise positive
kernels, including when the two prescribed colors differ. -/
theorem kernels_pos (h : Fin s → R) (A : Fin s → Fin s → R)
    (hh : ∀ i, 0 < h i) (hA : ∀ i j, 0 < A i j) (i j : Fin s) :
    let L := center (r := n + 2) h (pathWeight h A)
    0 < X L i j ∧ 0 < Y L i j := by
  intro L
  have hM (a b : Fin s) : 0 < pathWeight h A a b :=
    sum_pos (fun u _ => mul_pos (mul_pos (hA a u) (hh u)) (hA u b)) ⟨i, mem_univ _⟩
  have hL (z : Fin (n + 2) → Fin s) : 0 < L z :=
    sum_pos (fun c _ => mul_pos (hh c) (prod_pos fun a _ => pow_pos (hM c (z a)) _))
      ⟨i, mem_univ _⟩
  have hp (ε : ℤˣ) (z : Fin (n + 2) → Fin s) : 0 < parity L ε z := by
    unfold parity
    refine prod_pos fun σ _ => ?_
    split
    · exact hL _
    · exact one_pos
  exact ⟨pinned_pos _ (fun z => pow_pos (hp 1 z) 2) i j,
    pinned_pos _ (fun z => mul_pos (hp 1 z) (hp (-1) z)) i j⟩

end Positive
end NCV.KernelVIII
