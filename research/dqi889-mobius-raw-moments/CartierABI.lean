import Init.Omega

/-! Coefficient and restoration lemmas for the DQI Cartier phase interface.
    The scalar hypotheses instantiate to inverse Frobenius on a perfect
    characteristic-two field. This file does not model KickMix instructions. -/

namespace DQICartier

universe u
variable {F : Type u}

def finiteSum (zero : F) (add : F → F → F) (f : Nat → F) : Nat → F
  | 0 => zero
  | n + 1 => add (finiteSum zero add f n) (f n)

theorem finiteSum_congr (zero : F) (add : F → F → F)
    (f g : Nat → F) (n : Nat) (h : ∀ j, j < n → f j = g j) :
    finiteSum zero add f n = finiteSum zero add g n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [finiteSum]
    rw [ih (fun j hj => h j (by omega)), h n (by omega)]

theorem finiteSum_map (zero : F) (add : F → F → F) (m : F → F)
    (h0 : m zero = zero) (hadd : ∀ x y, m (add x y) = add (m x) (m y))
    (f : Nat → F) (n : Nat) :
    m (finiteSum zero add f n) = finiteSum zero add (fun j => m (f j)) n := by
  induction n with
  | zero => exact h0
  | succ n ih =>
    simp only [finiteSum]
    rw [hadd, ih]

def convolution (zero : F) (add mul : F → F → F) (a d : Nat → F) (n : Nat) : F :=
  finiteSum zero add (fun j => mul (a (n-j)) (d j)) (n+1)

-- Coefficients of a product with sum_j (d_j)^2 z^(2*j).
def timesSquaredSeries (zero : F) (add mul : F → F → F) (sq : F → F)
    (a d : Nat → F) (n : Nat) : F :=
  finiteSum zero add (fun j => mul (a (n-2*j)) (sq (d j))) (n/2+1)

def cartierSection (root : F → F) (b : Nat) (a : Nat → F) (i : Nat) : F :=
  root (a (2*i+b))

theorem section_times_squared (zero : F) (add mul : F → F → F)
    (sq root : F → F) (h0 : root zero = zero)
    (hadd : ∀ x y, root (add x y) = add (root x) (root y))
    (hmul : ∀ x y, root (mul x (sq y)) = mul (root x) y)
    (a d : Nat → F) (b i : Nat) (hb : b < 2) :
    cartierSection root b (timesSquaredSeries zero add mul sq a d) i =
      convolution zero add mul (cartierSection root b a) d i := by
  simp only [cartierSection, timesSquaredSeries, convolution]
  have hlen : (2*i+b)/2 = i := by omega
  rw [hlen, finiteSum_map zero add root h0 hadd]
  apply finiteSum_congr
  intro j hj
  have hindex : 2*i+b-2*j = 2*(i-j)+b := by omega
  simp only [hindex, hmul]

-- If F*D^2=U*D coefficientwise, the same D works after sectioning F.
theorem section_keeps_denominator (zero : F) (add mul : F → F → F)
    (sq root : F → F) (h0 : root zero = zero)
    (hadd : ∀ x y, root (add x y) = add (root x) (root y))
    (hmul : ∀ x y, root (mul x (sq y)) = mul (root x) y)
    (f u d : Nat → F) (b i : Nat) (hb : b < 2)
    (rational : ∀ n, timesSquaredSeries zero add mul sq f d n =
      convolution zero add mul u d n) :
    convolution zero add mul (cartierSection root b f) d i =
      cartierSection root b (convolution zero add mul u d) i := by
  rw [← section_times_squared zero add mul sq root h0 hadd hmul f d b i hb]
  unfold cartierSection
  rw [rational]

def tracedSection (root : F → F) (trace : F → Bool) (a : Nat → F) (n : Nat) : Nat → Bool
  | 0 => trace (a n)
  | steps+1 => tracedSection root trace (cartierSection root (n%2) a) (n/2) steps

theorem tracedSection_preserves_coefficient (root : F → F) (trace : F → Bool)
    (h : ∀ x, trace (root x) = trace x) (a : Nat → F) (n steps : Nat) :
    tracedSection root trace a n steps = trace (a n) := by
  induction steps generalizing a n with
  | zero => rfl
  | succ k ih =>
    simp only [tracedSection]
    rw [ih]
    unfold cartierSection
    have hindex : 2*(n/2)+n%2 = n := by omega
    rw [hindex, h]

theorem recurrence_unique (zero : F) (add mul : F → F → F) (d f g : Nat → F)
    (width : Nat) (initial : ∀ j, j < width → f j = g j)
    (hf : ∀ n, f (n+width) = finiteSum zero add (fun j => mul (d j) (f (n+j))) width)
    (hg : ∀ n, g (n+width) = finiteSum zero add (fun j => mul (d j) (g (n+j))) width) :
    f = g := by
  funext i
  induction i using Nat.strongRecOn with
  | ind i ih =>
    by_cases h : i < width
    · exact initial i h
    · have same : i-width+width = i := by omega
      calc
        f i = f (i-width+width) := congrArg f same.symm
        _ = g (i-width+width) := by
          rw [hf, hg]
          apply finiteSum_congr
          intro j hj
          rw [ih (i-width+j) (by omega)]
        _ = g i := congrArg g same

theorem hmr_phase_cancel (payload measured garbage : Bool) :
    (payload ^^ (measured && garbage)) ^^ (measured && garbage) = payload := by
  cases payload <;> cases measured <;> cases garbage <;> decide

theorem collision_blocks_inverse {A B : Type u} (forward : A → B)
    (a b : A) (collision : forward a = forward b) (different : a ≠ b) :
    ¬ ∃ inverse : B → A, (∀ x, inverse (forward x) = x) := by
  intro ⟨inverse, roundtrip⟩
  exact different ((roundtrip a).symm.trans ((congrArg inverse collision).trans (roundtrip b)))

theorem collision_blocks_diagonal_hmr_correction {A B : Type u}
    (survivors : A → B) (garbage : A → Bool) (a b : A)
    (collision : survivors a = survivors b) (different : garbage a ≠ garbage b) :
    ¬ ∃ correction : B → Bool, (∀ x, (true && garbage x) ^^ correction (survivors x) = false) := by
  intro ⟨fix, ok⟩
  have cancels : ∀ x, garbage x = fix (survivors x) := by
    intro x
    specialize ok x
    cases hg : garbage x <;> cases hc : fix (survivors x) <;> simp_all
  exact different ((cancels a).trans ((congrArg fix collision).trans (cancels b).symm))

theorem shear_roundtrip (low high contribution : Bool) :
    (low, (high ^^ contribution) ^^ contribution) = (low, high) := by
  cases low <;> cases high <;> cases contribution <;> decide

theorem cut_ledger :
    4094/128 = 31 ∧ 4094%128 = 126 ∧
    2*(31 + 15 + 2*7 + 4*3 + 8)*42 + (49+9)*42 = 9156 ∧
    840 + 39 ≤ 889 ∧ 10000 - 9156 = 844 := by
  decide

#print axioms section_times_squared
#print axioms section_keeps_denominator
#print axioms tracedSection_preserves_coefficient
#print axioms recurrence_unique
#print axioms hmr_phase_cancel
#print axioms collision_blocks_inverse
#print axioms collision_blocks_diagonal_hmr_correction
#print axioms shear_roundtrip
#print axioms cut_ledger

end DQICartier
