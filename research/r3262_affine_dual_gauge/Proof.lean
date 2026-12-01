import Std
set_option maxRecDepth 10000
namespace R3262AffineGauge

def sumXor {A : Type} (xs : List A) (f : A → Bool) : Bool :=
  match xs with
  | [] => false
  | x :: ys => f x ^^ sumXor ys f

theorem sumXor_zero {A : Type} (xs : List A) :
    sumXor xs (fun _ => false) = false := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [sumXor, ih]

theorem sumXor_add {A : Type} (xs : List A) (f g : A → Bool) :
    sumXor xs (fun x => f x ^^ g x) = (sumXor xs f ^^ sumXor xs g) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [sumXor, ih]
    cases f x <;> cases g x <;> cases sumXor xs f <;>
      cases sumXor xs g <;> decide

theorem transpose {A B : Type} (xs : List A) (ys : List B) (f : A → B → Bool) :
    sumXor xs (fun x => sumXor ys (f x)) =
    sumXor ys (fun y => sumXor xs (fun x => f x y)) := by
  induction xs with
  | nil =>
    simp only [sumXor]
    exact (sumXor_zero ys).symm
  | cons x xs ih =>
    simp only [sumXor, ih]
    rw [sumXor_add]

/-- Full phase transport: a public gauge may be chosen arbitrarily.
    c(x,y) represents the field trace contribution of error x and gauge coefficient y.
    This is the exact finite Boolean summation identity; field trace bilinearity is an ABI premise. -/
theorem gauge_phase {A B : Type} (errors : List A) (coeffs : List B)
    (m : A → Bool) (c : A → B → Bool) :
    sumXor errors m =
    ((sumXor errors (fun x => m x ^^ sumXor coeffs (c x))) ^^
      sumXor coeffs (fun y => sumXor errors (fun x => c x y))) := by
  rw [sumXor_add, transpose errors coeffs c]
  cases sumXor errors m <;>
    cases sumXor coeffs (fun y => sumXor errors (fun x => c x y)) <;> decide

/-- A correction multiplied by the anchor vanishing polynomial preserves each anchor. -/
theorem anchor_preserved {F : Type} (add mul : F → F → F) (zero : F)
    (hz : ∀ a, mul zero a = zero) (ha : ∀ a, add a zero = a)
    (p h a b x : F) (hh : h = zero) :
    add p (mul h (add a (mul b x))) = p := by
  rw [hh, hz, ha]

theorem gauge_involution (p g : Bool) : ((p ^^ g) ^^ g) = p := by
  cases p <;> cases g <;> decide

theorem degree_budget : (68 : Nat) + 1 + 1 = 70 := by decide

/-- Conditional score target, at equal paid and repetition factor and 900Q baseline. -/
theorem width_target : (33343589 : Nat)^3 * 900^2 >
    33360000^3 * 899^2 := by decide

#print axioms sumXor_zero
#print axioms sumXor_add
#print axioms transpose
#print axioms gauge_phase
#print axioms anchor_preserved
#print axioms gauge_involution
#print axioms degree_budget
#print axioms width_target
end R3262AffineGauge
