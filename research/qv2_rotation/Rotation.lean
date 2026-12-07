import Std
set_option maxRecDepth 10000
namespace QV2.RotationPortfolio

def rotate (i : Nat) : Nat := (i + 127) % 4095
def unrotate (i : Nat) : Nat := (i + 3968) % 4095

theorem unrotate_rotate (i : Nat) (h : i < 4095) :
    unrotate (rotate i) = i := by
  unfold unrotate rotate
  omega

theorem rotate_unrotate (i : Nat) (h : i < 4095) :
    rotate (unrotate i) = i := by
  unfold unrotate rotate
  omega

-- Error-value/mask pairing is unchanged by a simultaneous coordinate permutation.
def phase (mask : Nat → Nat) (dot : Nat → Nat → Bool) :
    List (Nat × Nat) → Bool
  | [] => false
  | p :: ps => Bool.xor (dot p.2 (mask p.1)) (phase mask dot ps)

theorem phase_rotation (es : List (Nat × Nat)) (mask : Nat → Nat)
    (dot : Nat → Nat → Bool) (h : ∀ p ∈ es, p.1 < 4095) :
    phase (fun i => mask (unrotate i)) dot
      (es.map (fun p => (rotate p.1, p.2))) = phase mask dot es := by
  induction es with
  | nil => simp only [List.map_nil, phase]
  | cons p ps ih =>
    have hp : p.1 < 4095 := h p (by simp)
    have ht : ∀ q ∈ ps, q.1 < 4095 := by
      intro q hq
      exact h q (by simp [hq])
    simp only [List.map_cons, phase]
    have hh := congrArg (fun i => dot p.2 (mask i)) (unrotate_rotate p.1 hp)
    exact congr (congrArg Bool.xor hh) (ih ht)

-- A common field scalar factors out of the sum of the syndrome terms.
-- This is an abstract distributivity lemma, not a formal proof of GF4096.
def foldMom {F : Type} (add : F → F → F) (zero : F) : List F → F
  | [] => zero
  | x :: xs => add x (foldMom add zero xs)

theorem scale_moment {F : Type} (add mul : F → F → F) (zero c : F)
    (xs : List F) (hz : mul c zero = zero)
    (hd : ∀ a b : F, mul c (add a b) = add (mul c a) (mul c b)) :
    foldMom add zero (xs.map (mul c)) = mul c (foldMom add zero xs) := by
  induction xs with
  | nil => simpa [foldMom] using hz.symm
  | cons x xs ih => simp only [List.map_cons, foldMom, ih, hd]

-- All copied prefix quantum actions are diagonal, so controlled phases
-- on a basis bit x can be accumulated by XOR in a classical debt bit.
theorem phase_debt_fusion (x b c : Bool) :
    Bool.xor (x && b) (x && c) = (x && Bool.xor b c) := by
  cases x <;> cases b <;> cases c <;> decide

def xorFold : List Bool → Bool
  | [] => false
  | b :: bs => Bool.xor b (xorFold bs)

theorem phase_debt_fold (x : Bool) (bs : List Bool) :
    xorFold (bs.map (fun b => x && b)) = (x && xorFold bs) := by
  induction bs with
  | nil => cases x <;> rfl
  | cons b bs ih =>
    simp only [List.map_cons, xorFold, ih, phase_debt_fusion]

-- Conditional cost theorem: the credit model must actually account for all
-- variable paid operations before this can be applied to the whole circuit.
def chooseCost (baseCost altCost credit0 credit1 : Nat) : Nat :=
  if credit0 < credit1 then altCost else baseCost

theorem choose_cost_le (baseCost altCost credit0 credit1 : Nat)
    (h : baseCost + credit0 = altCost + credit1) :
    chooseCost baseCost altCost credit0 credit1 ≤ baseCost := by
  unfold chooseCost
  split <;> omega

#print axioms unrotate_rotate
#print axioms rotate_unrotate
#print axioms phase_rotation
#print axioms scale_moment
#print axioms phase_debt_fusion
#print axioms phase_debt_fold
#print axioms choose_cost_le
end QV2.RotationPortfolio
