import Std
set_option warningAsError true
namespace TemporalCache

def bx := Bool.xor

/-- Capture the nonlinear increment of a dirty target without recomputing it. -/
theorem dirty_delta (c t a b : Bool) :
    bx (bx c t) (bx t (a && b)) = bx c (a && b) := by
  cases c <;> cases t <;> cases a <;> cases b <;> decide

theorem quotient_readout (p c l t : Bool) (h : p = bx c l) :
    bx (bx t c) l = bx t p := by
  rw [h]
  cases t <;> cases c <;> cases l <;> decide

theorem two_cache_readout (p c d l t : Bool) (h : p = bx (bx c d) l) :
    bx (bx (bx t c) d) l = bx t p := by
  rw [h]
  cases t <;> cases c <;> cases d <;> cases l <;> decide

/-- Measurement phase of a cached function is discharged from the later
    product and affine offset, assuming the exact quotient identity. -/
theorem quotient_phase (c a b l m : Bool) (h : c = bx (a && b) l) :
    bx (bx (c && m) (m && a && b)) (m && l) = false := by
  rw [h]
  cases a <;> cases b <;> cases l <;> cases m <;> decide

theorem deterministic_erase (c l : Bool) (h : c = l) :
    bx c l = false := by
  rw [h]
  cases l <;> decide

theorem affine_debt (m x y : Bool) :
    (m && bx x y) = bx (m && x) (m && y) := by
  cases m <;> cases x <;> cases y <;> decide

def dot (xs : List (Bool × Bool)) : Bool :=
  match xs with
  | [] => false
  | (a,b)::rest => bx (a && b) (dot rest)

theorem phase_pull_list (xs : List (Bool × Bool)) (m : Bool) :
    (m && dot xs) = dot (xs.map (fun ab => (m && ab.1,ab.2))) := by
  induction xs with
  | nil => cases m <;> rfl
  | cons x xs ih =>
    rcases x with ⟨a,b⟩
    change (m && bx (a && b) (dot xs)) =
      bx ((m && a) && b) (dot (xs.map (fun ab => (m && ab.1,ab.2))))
    rw [affine_debt, ih]
    cases m <;> cases a <;> cases b <;> rfl

/-- A carrier that has been reset may be moved from a zero wire to another
    zero wire without changing any other coordinate. -/
theorem carrier_move (p : Bool) :
    (bx p p, bx false p) = (false,p) := by cases p <;> decide

theorem row_xor_inverse (a b : Bool) :
    bx (bx b a) a = b := by cases a <;> cases b <;> decide

theorem row_swap_inverse (p : Bool × Bool) :
    Prod.swap (Prod.swap p) = p := by cases p <;> rfl

/-- Matrix equality on basis coefficients implies equality of binary
    linear evaluations on all inputs; no sampled-input assumption. -/
def linearEval (xs : List Nat) (row v : Nat → Bool) : Bool :=
  match xs with
  | [] => false
  | i :: is => bx (row i && v i) (linearEval is row v)

theorem coefficient_congr (xs : List Nat) (a b v : Nat → Bool)
    (h : ∀ i, a i = b i) :
    linearEval xs a v = linearEval xs b v := by
  induction xs with
  | nil => rfl
  | cons i is ih => simp only [linearEval, h i, ih]

/-- An explicit Boolean linear separator witnesses failure of membership:
    if every generator is killed, every finite XOR combination is killed. -/
def parity : List Bool → Bool
  | [] => false
  | a::xs => bx a (parity xs)

theorem parity_all_false (xs : List Bool) (h : ∀ x, x ∈ xs → x = false) :
    parity xs = false := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    have hx : x = false := h x (by simp)
    have hs : ∀ y, y ∈ xs → y = false := by
      intro y hy
      exact h y (by simp [hy])
    rw [parity, hx, ih hs]
    rfl

theorem separator_no_bypass (xs : List Bool) (p : Bool)
    (h : ∀ x, x ∈ xs → x = false) (hp : p = true) :
    parity xs ≠ p := by rw [parity_all_false xs h,hp]; decide

theorem observed_rank_counts :
    (241+230+213+212+213+230+213+230+205+212+212+230+209+206+206 : Nat) = 3262 ∧
    35+14*30 = (455 : Nat) := by decide

#print axioms dirty_delta
#print axioms quotient_readout
#print axioms two_cache_readout
#print axioms quotient_phase
#print axioms deterministic_erase
#print axioms affine_debt
#print axioms phase_pull_list
#print axioms carrier_move
#print axioms row_xor_inverse
#print axioms row_swap_inverse
#print axioms coefficient_congr
#print axioms parity_all_false
#print axioms separator_no_bypass
#print axioms observed_rank_counts
end TemporalCache
