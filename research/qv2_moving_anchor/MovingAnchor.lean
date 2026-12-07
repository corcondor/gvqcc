import Std
namespace QV2.MovingAnchor

-- Boolean ANF parity on a cube. Each mask bit selects a variable in a monomial.
def ones : List Bool → Nat
  | [] => 0
  | m :: ms => (if m then 1 else 0) + ones ms

def monomial : List Bool → List Bool → Bool
  | [], _ => true
  | _ :: _, [] => false
  | m :: ms, x :: xs => (!m || x) && monomial ms xs

-- XOR over all assignments to the low-coordinate variables, with z the
-- high-coordinate factor of the monomial.
def cubeParity : List Bool → Bool → Bool
  | [], z => z
  | m :: ms, z =>
    Bool.xor (cubeParity ms (!m && z)) (cubeParity ms z)

theorem cubeParity_formula (mask : List Bool) (z : Bool) :
    cubeParity mask z = (mask.all id && z) := by
  induction mask generalizing z with
  | nil => cases z <;> rfl
  | cons m ms ih =>
    simp only [cubeParity, ih, List.all_cons, id_eq]
    cases m <;> cases z <;> cases (ms.all id) <;> decide

theorem ones_eq_length (ms : List Bool) (h : ms.all id = true) :
    ones ms = ms.length := by
  induction ms with
  | nil => rfl
  | cons m ms ih =>
    cases m with
    | false => simp at h
    | true =>
      have hm : ms.all id = true := by simpa using h
      have he := ih hm
      simp [ones, he, Nat.add_comm]

theorem monomial_zero_degree (ms xs : List Bool)
    (h : ones ms = 0) (hl : ms.length = xs.length) :
    monomial ms xs = true := by
  induction ms generalizing xs with
  | nil => rfl
  | cons m ms ih =>
    cases xs with
    | nil => simp at hl
    | cons x xs =>
      cases m with
      | true => simp [ones] at h
      | false =>
        have hm : ones ms = 0 := by simpa [ones] using h
        have hn : ms.length = xs.length := by simpa using hl
        simp [monomial, ih xs hm hn]

-- Degree <=6 guarantees that the parity of each monomial over any of the
-- 64-point parallel affine blocks is independent of the other coordinates.
theorem degree_six_block_constant (lo hi xs ys : List Bool)
    (hl : lo.length = 6)
    (hd : ones lo + ones hi ≤ 6)
    (hx : hi.length = xs.length) (hy : hi.length = ys.length) :
    cubeParity lo (monomial hi xs) = cubeParity lo (monomial hi ys) := by
  rw [cubeParity_formula, cubeParity_formula]
  cases h : lo.all id with
  | false => rfl
  | true =>
    have he := ones_eq_length lo h
    have hz : ones hi = 0 := by omega
    rw [monomial_zero_degree hi xs hz hx, monomial_zero_degree hi ys hz hy]

def xorSum : List Bool → Bool
  | [] => false
  | x :: xs => Bool.xor x (xorSum xs)

def parityOfANF (terms : List (List Bool × List Bool)) (high : List Bool) : Bool :=
  xorSum (terms.map (fun p => cubeParity p.1 (monomial p.2 high)))

theorem anf_block_constant (terms : List (List Bool × List Bool))
    (xs ys : List Bool)
    (h : ∀ p ∈ terms, p.1.length = 6 ∧ ones p.1 + ones p.2 ≤ 6 ∧
       p.2.length = xs.length ∧ p.2.length = ys.length) :
    parityOfANF terms xs = parityOfANF terms ys := by
  induction terms with
  | nil => rfl
  | cons p ps ih =>
    have hp := h p (by simp)
    have ht : ∀ q ∈ ps, q.1.length = 6 ∧ ones q.1 + ones q.2 ≤ 6 ∧
       q.2.length = xs.length ∧ q.2.length = ys.length := by
      intro q hq
      exact h q (by simp [hq])
    have headEq := degree_six_block_constant p.1 p.2 xs ys hp.1 hp.2.1 hp.2.2.1 hp.2.2.2
    simp only [parityOfANF, List.map_cons, xorSum] at *
    rw [headEq, ih ht]

-- The cached block sum can be reused at any later block with the same parity.
theorem moving_anchor_restore (anchor block rest last : Bool)
    (h : anchor = block) (hblock : block = Bool.xor rest last) :
    Bool.xor anchor rest = last := by
  rw [h, hblock]
  cases rest <;> cases last <;> decide

theorem moving_anchor_close (a b : Bool) (h : a = b) :
    Bool.xor a b = false := by
  subst b
  cases a <;> decide

def selectCount (base alt : Nat) (eligible : Bool) : Nat :=
  if eligible && decide (base < alt) then alt else base

-- When the fixed endpoint chart remains eligible, the moving chart must
-- include it (or a chart at least as good). When it is not eligible, the
-- unchanged baseline is still an explicit fallback.
theorem selection_no_regression (base fixed moving : Nat)
    (fixedOK movingOK : Bool)
    (h : fixedOK = true → movingOK = true ∧ fixed ≤ moving) :
    selectCount base fixed fixedOK ≤ selectCount base moving movingOK := by
  by_cases hf : base < fixed <;> by_cases hm : base < moving <;>
    cases fixedOK <;> cases movingOK <;> simp_all [selectCount] <;> omega

theorem width : 865 + 10 + 13 + 1 = (889 : Nat) := by decide

#print axioms cubeParity_formula
#print axioms ones_eq_length
#print axioms monomial_zero_degree
#print axioms degree_six_block_constant
#print axioms anf_block_constant
#print axioms moving_anchor_restore
#print axioms moving_anchor_close
#print axioms selection_no_regression
#print axioms width
end QV2.MovingAnchor
