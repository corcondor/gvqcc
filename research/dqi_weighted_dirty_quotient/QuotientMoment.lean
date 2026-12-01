import Std
set_option warningAsError true
namespace QuotientMoment

/-- Laws used by the weighted moment contraction. These are explicit hypotheses
    about the supplied scalar operations, not additional Lean axioms. -/
structure Algebra (F : Type) where
  zero : F
  one : F
  add : F → F → F
  mul : F → F → F
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  add_comm : ∀ x y, add x y = add y x
  add_zero : ∀ x, add x zero = x
  mul_zero : ∀ x, mul x zero = zero
  zero_mul : ∀ x, mul zero x = zero
  mul_assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z)
  mul_comm : ∀ x y, mul x y = mul y x
  mul_add : ∀ x y z, mul x (add y z) = add (mul x y) (mul x z)

variable {F : Type} (A : Algebra F)

def sumMap {T : Type} (xs : List T) (f : T → F) : F :=
  match xs with
  | [] => A.zero
  | x :: rest => A.add (f x) (sumMap rest f)

theorem zero_add (x : F) : A.add A.zero x = x := by
  rw [A.add_comm, A.add_zero]

theorem sum_congr {T : Type} (xs : List T) (f g : T → F)
    (h : ∀ x, x ∈ xs → f x = g x) :
    sumMap A xs f = sumMap A xs g := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    have hx := h x (by simp)
    have hs : ∀ y, y ∈ xs → f y = g y := by
      intro y hy
      exact h y (by simp [hy])
    simp only [sumMap, hx, ih hs]

theorem add_shuffle (a b c d : F) :
    A.add (A.add a b) (A.add c d) = A.add (A.add a c) (A.add b d) := by
  calc
    _ = A.add a (A.add b (A.add c d)) := A.add_assoc a b _
    _ = A.add a (A.add (A.add b c) d) := by rw [A.add_assoc b c d]
    _ = A.add a (A.add (A.add c b) d) := by rw [A.add_comm b c]
    _ = A.add a (A.add c (A.add b d)) := by rw [A.add_assoc c b d]
    _ = _ := (A.add_assoc a c _).symm

theorem sum_zero {T : Type} (xs : List T) :
    sumMap A xs (fun _ => A.zero) = A.zero := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp only [sumMap, ih, A.add_zero]

theorem sum_add {T : Type} (xs : List T) (f g : T → F) :
    sumMap A xs (fun x => A.add (f x) (g x)) =
      A.add (sumMap A xs f) (sumMap A xs g) := by
  induction xs with
  | nil => exact (A.add_zero A.zero).symm
  | cons x xs ih =>
    simp only [sumMap, ih]
    exact add_shuffle A (f x) (g x) (sumMap A xs f) (sumMap A xs g)

theorem sum_scale {T : Type} (xs : List T) (c : F) (f : T → F) :
    A.mul c (sumMap A xs f) = sumMap A xs (fun x => A.mul c (f x)) := by
  induction xs with
  | nil => exact A.mul_zero c
  | cons x xs ih => simp only [sumMap, A.mul_add, ih]

theorem sum_swap {T U : Type} (xs : List T) (ys : List U) (f : T → U → F) :
    sumMap A xs (fun x => sumMap A ys (f x)) =
      sumMap A ys (fun y => sumMap A xs (fun x => f x y)) := by
  induction xs with
  | nil =>
    change A.zero = sumMap A ys (fun _ => A.zero)
    exact (sum_zero A ys).symm
  | cons x xs ih =>
    change A.add (sumMap A ys (f x)) (sumMap A xs (fun z => sumMap A ys (f z))) =
      sumMap A ys (fun y => A.add (f x y) (sumMap A xs (fun z => f z y)))
    rw [ih]
    exact (sum_add A ys (f x) (fun y => sumMap A xs (fun z => f z y))).symm

def pow (x : F) : Nat → F
  | 0 => A.one
  | n+1 => A.mul (pow x n) x

abbrev Poly (F : Type) := List (Nat × F)
abbrev Roots (F : Type) := List (F × F)
def eval (p : Poly F) (x : F) : F :=
  sumMap A p (fun t => A.mul t.2 (pow A x t.1))
def moment (roots : Roots F) (k : Nat) : F :=
  sumMap A roots (fun r => A.mul r.2 (pow A r.1 k))
def contraction (roots : Roots F) (p : Poly F) : F :=
  sumMap A p (fun t => A.mul t.2 (moment A roots t.1))
def weightedEval (roots : Roots F) (p : Poly F) : F :=
  sumMap A roots (fun r => A.mul r.2 (eval A p r.1))

theorem mul_swap (w c x : F) :
    A.mul w (A.mul c x) = A.mul c (A.mul w x) := by
  rw [← A.mul_assoc, A.mul_comm w c, A.mul_assoc]

/-- Exact transpose of the finite weighted power sum. -/
theorem moment_contraction (roots : Roots F) (p : Poly F) :
    weightedEval A roots p = contraction A roots p := by
  unfold weightedEval contraction
  calc
    _ = sumMap A roots (fun r => sumMap A p
          (fun t => A.mul r.2 (A.mul t.2 (pow A r.1 t.1)))) := by
      apply sum_congr A
      intro r _
      exact sum_scale A p r.2 _
    _ = sumMap A p (fun t => sumMap A roots
          (fun r => A.mul r.2 (A.mul t.2 (pow A r.1 t.1)))) :=
      sum_swap A roots p _
    _ = sumMap A p (fun t => sumMap A roots
          (fun r => A.mul t.2 (A.mul r.2 (pow A r.1 t.1)))) := by
      apply sum_congr A
      intro t _
      apply sum_congr A
      intro r _
      exact mul_swap A r.2 t.2 _
    _ = _ := by
      apply sum_congr A
      intro t _
      exact (sum_scale A roots t.2 _).symm

/-- A reduction modulo a locator preserves the weighted phase. The supplied
    division and root-vanishing premises must be established for the actual
    decoder; this theorem is not a proof of the KMB or of BM. -/
theorem quotient_contraction (roots : Roots F) (g r p q : Poly F)
    (hdiv : ∀ x, eval A g x = A.add (eval A r x)
      (A.mul (eval A p x) (eval A q x)))
    (hroot : ∀ z, z ∈ roots → eval A p z.1 = A.zero) :
    weightedEval A roots g = contraction A roots r := by
  rw [← moment_contraction A roots r]
  unfold weightedEval
  apply sum_congr A
  intro z hz
  rw [hdiv, hroot z hz, A.zero_mul, A.add_zero]

theorem trace_phase (trace : F → Bool) (roots : Roots F) (g r p q : Poly F)
    (hdiv : ∀ x, eval A g x = A.add (eval A r x)
      (A.mul (eval A p x) (eval A q x)))
    (hroot : ∀ z, z ∈ roots → eval A p z.1 = A.zero) :
    trace (weightedEval A roots g) = trace (contraction A roots r) :=
  congrArg trace (quotient_contraction A roots g r p q hdiv hroot)

theorem dirty_echo (u d v : Bool) :
    (u && d) ^^ (u && (d ^^ v)) = (u && v) := by
  cases u <;> cases d <;> cases v <;> decide

theorem dirty_restore (d v : Bool) : (d ^^ v) ^^ v = d := by
  cases d <;> cases v <;> decide

theorem measured_component_budget :
    3247 + 28615 + 3247 = (35109 : Nat) ∧
    37913 - 35109 = (2804 : Nat) ∧
    840 + 55 = (895 : Nat) := by decide

#print axioms zero_add
#print axioms sum_congr
#print axioms add_shuffle
#print axioms sum_zero
#print axioms sum_add
#print axioms sum_scale
#print axioms sum_swap
#print axioms mul_swap
#print axioms moment_contraction
#print axioms quotient_contraction
#print axioms trace_phase
#print axioms dirty_echo
#print axioms dirty_restore
#print axioms measured_component_budget

/-- Product interchange needed to move from positive to reciprocal powers. -/
theorem mul_shuffle (a b c d : F) :
    A.mul (A.mul a b) (A.mul c d) = A.mul (A.mul a c) (A.mul b d) := by
  calc
    _ = A.mul a (A.mul b (A.mul c d)) := A.mul_assoc a b _
    _ = A.mul a (A.mul (A.mul b c) d) := by rw [A.mul_assoc b c d]
    _ = A.mul a (A.mul (A.mul c b) d) := by rw [A.mul_comm b c]
    _ = A.mul a (A.mul c (A.mul b d)) := by rw [A.mul_assoc c b d]
    _ = _ := (A.mul_assoc a c _).symm

theorem reciprocal_power_add (x y : F)
    (hxy : A.mul x y = A.one) (h1 : ∀ a, A.mul a A.one = a)
    (n j : Nat) :
    A.mul (pow A x (n+j)) (pow A y j) = pow A x n := by
  induction j with
  | zero =>
    simpa only [Nat.add_zero, pow] using h1 (pow A x n)
  | succ j ih =>
    change A.mul (A.mul (pow A x (n+j)) x)
      (A.mul (pow A y j) y) = pow A x n
    rw [mul_shuffle A, hxy, h1, ih]

/-- For reciprocal roots y=x^{-1}, weights e*x^d have moments S_{d-j}.
    Use n=d-j, n+j=d. This permits a constant-one locator chart without
    dividing by its leading coefficient. -/
theorem reciprocal_moment (rows : List (F × F × F))
    (hxy : ∀ r, r ∈ rows → A.mul r.1 r.2.1 = A.one)
    (h1 : ∀ a, A.mul a A.one = a) (n j : Nat) :
    sumMap A rows (fun r => A.mul (A.mul r.2.2 (pow A r.1 (n+j))) (pow A r.2.1 j)) =
      sumMap A rows (fun r => A.mul r.2.2 (pow A r.1 n)) := by
  apply sum_congr A
  intro r hr
  rw [A.mul_assoc, reciprocal_power_add A r.1 r.2.1 (hxy r hr) h1 n j]

#print axioms mul_shuffle
#print axioms reciprocal_power_add
#print axioms reciprocal_moment
end QuotientMoment
