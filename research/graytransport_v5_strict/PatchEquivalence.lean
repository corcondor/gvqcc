import Std

namespace PatchEquivalence

abbrev Row := Nat → Bool
abbrev State := Nat → Bool
abbrev Chart := Nat → Row

def dot : Nat → Row → State → Bool
  | 0, _, _ => false
  | n+1, r, x => dot n r x ^^ (r n && x n)

def xorRow (a b : Row) : Row := fun i => a i ^^ b i

theorem dot_xor (n : Nat) (a b : Row) (x : State) :
    dot n (xorRow a b) x = (dot n a x ^^ dot n b x) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    change (dot n (xorRow a b) x ^^ ((a n ^^ b n) && x n)) =
      ((dot n a x ^^ (a n && x n)) ^^ (dot n b x ^^ (b n && x n)))
    rw [ih]
    generalize dot n a x = u
    generalize dot n b x = v
    cases u <;> cases v <;> cases (a n) <;> cases (b n) <;> cases (x n) <;> decide

def update (f : Nat → α) (i : Nat) (v : α) : Nat → α :=
  fun j => if j = i then v else f j

def exchange (f : Nat → α) (a b : Nat) : Nat → α :=
  fun j => if j = a then f b else if j = b then f a else f j

inductive AffineOp where
  | cx : Nat → Nat → AffineOp
  | flip : Nat → AffineOp
  | swap : Nat → Nat → AffineOp

def rowStep (one : Row) (o : AffineOp) (r : Chart) : Chart :=
  match o with
  | .cx a b => update r b (xorRow (r b) (r a))
  | .flip a => update r a (xorRow (r a) one)
  | .swap a b => exchange r a b

def bitStep (one : Bool) (o : AffineOp) (s : State) : State :=
  match o with
  | .cx a b => update s b (s b ^^ s a)
  | .flip a => update s a (s a ^^ one)
  | .swap a b => exchange s a b

def evalChart (n : Nat) (r : Chart) (x : State) : State :=
  fun i => dot n (r i) x

theorem row_step_sound (n : Nat) (one : Row) (o : AffineOp) (r : Chart) (x : State) :
    evalChart n (rowStep one o r) x =
      bitStep (dot n one x) o (evalChart n r x) := by
  funext j
  cases o with
  | cx a b =>
    by_cases h : j = b
    · simp only [evalChart, rowStep, bitStep, update, ite_eq_left h, dot_xor]
    · simp only [evalChart, rowStep, bitStep, update, ite_eq_right h]
  | flip a =>
    by_cases h : j = a
    · simp only [evalChart, rowStep, bitStep, update, ite_eq_left h, dot_xor]
    · simp only [evalChart, rowStep, bitStep, update, ite_eq_right h]
  | swap a b =>
    simp only [evalChart, rowStep, bitStep, exchange]
    by_cases h : j = a
    · simp only [ite_eq_left h]
    · simp only [ite_eq_right h]
      by_cases k : j = b
      · simp only [ite_eq_left k]
      · simp only [ite_eq_right k]

def runRows (one : Row) : List AffineOp → Chart → Chart
  | [], r => r
  | o :: os, r => runRows one os (rowStep one o r)

def runBits (one : Bool) : List AffineOp → State → State
  | [], s => s
  | o :: os, s => runBits one os (bitStep one o s)

theorem row_run_sound (n : Nat) (one : Row) (os : List AffineOp)
    (r : Chart) (x : State) :
    evalChart n (runRows one os r) x =
      runBits (dot n one x) os (evalChart n r x) := by
  induction os generalizing r with
  | nil => rfl
  | cons o os ih =>
    simp only [runRows, runBits]
    rw [ih, row_step_sound]

/-- Equal affine matrices imply equal values for every input. The concrete
matrix equality is a premise, checked by the external exact certificate. -/
theorem affine_block_equiv (n : Nat) (one : Row) (os ps : List AffineOp)
    (r : Chart) (x : State) (h : runRows one os r = runRows one ps r) :
    runBits (dot n one x) os (evalChart n r x) =
      runBits (dot n one x) ps (evalChart n r x) := by
  calc
    _ = evalChart n (runRows one os r) x := (row_run_sound n one os r x).symm
    _ = evalChart n (runRows one ps r) x := congrArg (fun c => evalChart n c x) h
    _ = _ := row_run_sound n one ps r x

theorem phase_delta (g a b c d : Bool) :
    ((g && a && b) ^^ (g && c && d)) =
      (((g && (a ^^ c)) && b) ^^ ((g && c) && (b ^^ d))) := by
  cases g <;> cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem phase_delta_linear (g a b : Bool) :
    ((g && a) ^^ (g && b)) = (g && (a ^^ b)) := by
  cases g <;> cases a <;> cases b <;> decide

/-- The conditional phase's target is a sum of controlled live forms.
If none of the controls is true, every summand is zero. -/
def anyGuard : List (Bool × Bool) → Bool
  | [] => false
  | p :: ps => p.1 || anyGuard ps

def maskedSum : List (Bool × Bool) → Bool
  | [] => false
  | p :: ps => (p.1 && p.2) ^^ maskedSum ps

theorem masked_zero (ps : List (Bool × Bool)) (h : anyGuard ps = false) :
    maskedSum ps = false := by
  induction ps with
  | nil => rfl
  | cons p ps ih =>
    rcases p with ⟨g, v⟩
    cases g with
    | false =>
      have h' : anyGuard ps = false := by simpa only [anyGuard, Bool.false_or] using h
      simpa only [maskedSum, Bool.false_and, Bool.false_xor] using ih h'
    | true =>
      simp [anyGuard] at h

theorem guarded_observer (ps : List (Bool × Bool)) (a b : Bool) :
    ((anyGuard ps && a && b) && maskedSum ps) =
      ((a && b) && maskedSum ps) := by
  cases h : anyGuard ps with
  | false => rw [masked_zero ps h]; cases a <;> cases b <;> decide
  | true => cases a <;> cases b <;> cases (maskedSum ps) <;> decide

abbrev Mono := List Nat
abbrev Poly := List Mono

def mEval : Mono → State → Bool
  | [], _ => true
  | i :: m, x => x i && mEval m x

def pEval : Poly → State → Bool
  | [], _ => false
  | m :: p, x => mEval m x ^^ pEval p x

theorem monomial_mul (m n : Mono) (x : State) :
    mEval (m ++ n) x = (mEval m x && mEval n x) := by
  induction m with
  | nil => simp [mEval]
  | cons i m ih =>
    simp only [List.cons_append, mEval, ih]
    cases (x i) <;> cases (mEval m x) <;> cases (mEval n x) <;> decide

theorem monomial_idempotent (i : Nat) (m : Mono) (x : State) :
    mEval (i :: i :: m) x = mEval (i :: m) x := by
  simp only [mEval]
  cases (x i) <;> cases (mEval m x) <;> decide

theorem monomial_swap (i j : Nat) (m : Mono) (x : State) :
    mEval (i :: j :: m) x = mEval (j :: i :: m) x := by
  simp only [mEval]
  cases (x i) <;> cases (x j) <;> cases (mEval m x) <;> decide

theorem poly_xor (p q : Poly) (x : State) :
    pEval (p ++ q) x = (pEval p x ^^ pEval q x) := by
  induction p with
  | nil => simp [pEval]
  | cons m p ih =>
    simp only [List.cons_append, pEval, ih]
    cases (mEval m x) <;> cases (pEval p x) <;> cases (pEval q x) <;> decide

theorem monomial_times_poly (m : Mono) (p : Poly) (x : State) :
    pEval (p.map (fun n => m ++ n)) x = (mEval m x && pEval p x) := by
  induction p with
  | nil => simp [pEval]
  | cons n p ih =>
    simp only [List.map_cons, pEval, monomial_mul, ih]
    cases (mEval m x) <;> cases (mEval n x) <;> cases (pEval p x) <;> decide

def multiply (p q : Poly) : Poly := p.flatMap (fun m => q.map (fun n => m ++ n))

theorem polynomial_mul (p q : Poly) (x : State) :
    pEval (multiply p q) x = (pEval p x && pEval q x) := by
  induction p with
  | nil => simp [multiply, pEval]
  | cons m p ih =>
    change pEval ((q.map (fun n => m ++ n)) ++ multiply p q) x =
      ((mEval m x ^^ pEval p x) && pEval q x)
    rw [poly_xor, monomial_times_poly, ih]
    cases (mEval m x) <;> cases (pEval p x) <;> cases (pEval q x) <;> decide

theorem duplicate_terms (m : Mono) (p : Poly) (x : State) :
    pEval (m :: m :: p) x = pEval p x := by
  simp only [pEval]
  cases (mEval m x) <;> cases (pEval p x) <;> decide

theorem poly_swap (m n : Mono) (p : Poly) (x : State) :
    pEval (m :: n :: p) x = pEval (n :: m :: p) x := by
  simp only [pEval]
  cases (mEval m x) <;> cases (mEval n x) <;> cases (pEval p x) <;> decide

/-- Dead private classical bits can be discarded only if each following
observable transition respects the projection. The tape scan establishes
the concrete no-read condition separately. -/
def runSteps (step : γ → σ → σ) : List γ → σ → σ
  | [], s => s
  | g :: gs, s => runSteps step gs (step g s)

theorem suffix_view (step : γ → σ → σ) (view : σ → τ)
    (h : ∀ g s t, view s = view t → view (step g s) = view (step g t))
    (gs : List γ) (s t : σ) (eq : view s = view t) :
    view (runSteps step gs s) = view (runSteps step gs t) := by
  induction gs generalizing s t with
  | nil => exact eq
  | cons g gs ih =>
    simp only [runSteps]
    exact ih (step g s) (step g t) (h g s t eq)

#print axioms dot_xor
#print axioms row_step_sound
#print axioms row_run_sound
#print axioms affine_block_equiv
#print axioms phase_delta
#print axioms phase_delta_linear
#print axioms masked_zero
#print axioms guarded_observer
#print axioms monomial_mul
#print axioms monomial_idempotent
#print axioms monomial_swap
#print axioms poly_xor
#print axioms monomial_times_poly
#print axioms polynomial_mul
#print axioms duplicate_terms
#print axioms poly_swap
#print axioms suffix_view

end PatchEquivalence
