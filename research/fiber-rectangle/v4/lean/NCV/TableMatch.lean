import NCV.Polynomial
import NCV.Certificates

/-! Compare the directed sign-sum table with the path-profile transform. -/
namespace NCV.Tour

open NCV.Certificates

def reference : Poly := [
  (0,[1]), (44,[0,-44]), (0,[0,112,656]), (0,[0,-224,-2752,-3904]),
  (0,[0,416,6720,18944,8192]), (0,[0,-640,-11776,-46080,-33792,-4096]),
  (0,[0,512,15872,65024,58368,8192]), (0,[0,0,-13312,-53248,-40960,-4096]),
  (0,[0,0,4096,18432,8192])]

private theorem fact_eq (n : ℕ) : fact n = n.factorial := by
  induction n with
  | zero => rfl
  | succ n ih => rw [fact, ih, Nat.factorial_succ]

private theorem binom_eq (n k : ℕ) : binom n k = n.choose k := by
  unfold binom
  split
  · exact (Nat.choose_eq_zero_of_lt ‹k > n›).symm
  · rw [fact_eq, fact_eq, fact_eq, Nat.choose_eq_factorial_div_factorial (by omega)]

/-- For `k = i + 1` edges and `p = q + 1` paths, the multiplier is
`(-2)^k 2^p`, i.e. `-4` times the powers in `Certificates.coeff`. -/
private def encodeRow (i q : ℕ) : List ℕ → List ℤ
  | [] => []
  | c :: cs => (-4 * (-2)^i * 2^q * c : ℤ) :: encodeRow i (q+1) cs

private def encode (i : ℕ) : Table → Poly
  | [] => []
  | s :: t => (0, 0 :: encodeRow i 0 s.tail) :: encode (i+1) t

private theorem dot_zero (v : List ℤ) : dot (fun _ => 0) v = 0 := by
  induction v with
  | nil => rfl
  | cons a v ih => simp only [dot, mul_zero, zero_add, ih]

private theorem dot_encode (f : ℕ → ℤ) (i r l : ℕ) (s : List ℕ)
    (hf : ∀ q, l ≤ q → f q = 0) :
    dot f (encodeRow i r s) = ((List.range l).map fun q =>
      -4 * (-2)^i * 2^(r+q) * (s[q]?.getD 0 : ℤ) * f q).sum := by
  induction l generalizing f r s with
  | zero =>
    rw [show f = fun _ => 0 from funext fun q => hf q (Nat.zero_le q), dot_zero]
    rfl
  | succ l ih =>
    cases s with
    | nil => simp [encodeRow, dot]
    | cons c s =>
      rw [encodeRow, dot, ih (fun q => f (q+1)) (r+1) s (fun q h => hf _ (by omega))]
      simp only [List.range_succ_eq_map, List.map_cons, List.sum_cons, List.map_map,
        Nat.add_right_comm r 1, Nat.add_assoc]
      rfl

private def rowSum (n j i : ℕ) (s : List ℕ) : ℤ :=
  ((List.range (j-(i+1))).map fun q =>
    ((s[q+1]?.getD 0 : ℕ) : ℤ) * coeff n j (i+1) (q+1)).sum

private theorem row_eq (n j i : ℕ) (s : List ℕ) :
    dot (base (n-(i+1)) (j-(i+1))) (0 :: encodeRow i 0 s.tail) = -4 * rowSum n j i s := by
  rw [dot, zero_mul, zero_add, dot_encode _ _ _ (j-(i+1)) _ (by
    intro q h
    exact if_neg (by omega))]
  unfold rowSum
  rw [← List.sum_map_mul_left]
  congr 1
  apply List.map_congr_left
  intro q hq
  have hq' := List.mem_range.mp hq
  rw [List.getElem?_tail, base, if_pos (by omega), coeff, binom_eq, fact_eq]
  simp only [Nat.zero_add, Nat.add_sub_cancel]
  ring

private theorem eval_step (v : List ℤ) (p : Poly) (n j : ℕ) :
    eval ((0, 0 :: v) :: p) n j = dot (base n j) (0 :: v) + eval p (n-1) (j-1) := by
  cases j with
  | zero =>
    have hz : (fun i => base n 0 (i+1)) = (fun _ => 0) := by
      funext i
      exact if_neg (by omega)
    rw [eval_zero, dot, zero_mul, zero_add, hz, dot_zero, Nat.zero_sub, eval_zero, zero_add]
  | succ j => simp [eval]

private theorem eval_encode (n j i l : ℕ) (t : Table) (h : j = i + l) :
    eval (encode i t) (n-(i+1)) (j-(i+1)) =
      -4 * ((List.range l).map fun k => rowSum n j (i+k) (t[k]?.getD [])).sum := by
  induction l generalizing i t with
  | zero => simp [show j - (i+1) = 0 by omega]
  | succ l ih =>
    cases t with
    | nil => simp [encode, eval, rowSum]
    | cons s t =>
      rw [encode, eval_step, row_eq, Nat.sub_sub, Nat.sub_sub, ih (i+1) t (by omega)]
      simp only [List.range_succ_eq_map, List.map_cons, List.sum_cons, List.map_map,
        Nat.add_right_comm i 1, Nat.add_assoc,
        mul_add]
      rfl

private theorem common_eval (n j : ℕ) :
    eval (encode 0 commonTable) (n-1) (j-1) =
      -4 * NCV.Certificates.expansion treeA n j := by
  rw [NCV.Certificates.expansion, (treeCycles j).1, Nat.cast_zero, mul_zero, zero_add]
  have h := eval_encode n j 0 j commonTable (by omega)
  simp only [Nat.zero_add] at h
  rw [h]
  simp [transform, rowSum, pathCount, profileA, count]

/-- The `44` in the second row is visible only at length two. At all target
lengths the only term apart from the encoded profile is the empty subset. -/
private theorem split_reference (n j : ℕ) (hj : 3 ≤ j) :
    eval reference n j = base n j 0 + eval (encode 0 commonTable) (n-1) (j-1) := by
  obtain ⟨u, rfl⟩ : ∃ u, j = u + 3 := ⟨j-3, by omega⟩
  have hs : reference = (0,[1]) :: (44,[0,-44]) :: (encode 0 commonTable).tail := by
    rfl
  have ht : encode 0 commonTable = (0,[0,-44]) :: (encode 0 commonTable).tail := by
    rfl
  rw [hs, eval, eval, show u + 3 - 1 = u + 2 by omega]
  conv_rhs => rw [ht]
  simp [eval, dot]

-- Keep the ambient bounds in the interface; the arithmetic needs only `3 ≤ j`.
set_option linter.unusedVariables false in
theorem reference_eval (n j : ℕ) (hn : 12 ≤ n) (hj : 3 ≤ j) (hjn : j ≤ n) :
    eval reference n j = base n j 0 - 4 * NCV.Certificates.expansion NCV.Certificates.treeA n j := by
  rw [split_reference n j hj, common_eval, neg_mul, sub_eq_add_neg]

end NCV.Tour
