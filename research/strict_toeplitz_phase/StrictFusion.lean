import Std

set_option warningAsError true
namespace StrictFusion

def bx := Bool.xor

theorem xor_shuffle (a b c d : Bool) :
    bx (bx a b) (bx c d) = bx (bx a c) (bx b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem and_xor (a b c : Bool) :
    (a && bx b c) = bx (a && b) (a && c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem mul_swap (a b c : Bool) :
    (a && (b && c)) = (c && (b && a)) := by
  cases a <;> cases b <;> cases c <;> decide

def parity {A : Type} (xs : List A) (f : A → Bool) : Bool :=
  match xs with
  | [] => false
  | x :: rest => bx (f x) (parity rest f)

theorem parity_false {A : Type} (xs : List A) :
    parity xs (fun _ => false) = false := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [parity, ih, bx]

theorem parity_congr {A : Type} (xs : List A) (f g : A → Bool)
    (h : ∀ x, f x = g x) : parity xs f = parity xs g := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp only [parity, h x, ih]

theorem parity_xor {A : Type} (xs : List A) (f g : A → Bool) :
    parity xs (fun x => bx (f x) (g x)) = bx (parity xs f) (parity xs g) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [parity, ih]
    exact xor_shuffle (f x) (g x) (parity xs f) (parity xs g)

theorem parity_and {A : Type} (xs : List A) (b : Bool) (f : A → Bool) :
    (b && parity xs f) = parity xs (fun x => b && f x) := by
  induction xs with
  | nil => cases b <;> rfl
  | cons x xs ih =>
    simp only [parity, ← ih]
    exact and_xor b (f x) (parity xs f)

theorem parity_swap {A B : Type} (xs : List A) (ys : List B) (f : A → B → Bool) :
    parity xs (fun x => parity ys (f x)) =
      parity ys (fun y => parity xs (fun x => f x y)) := by
  induction xs with
  | nil =>
    change false = parity ys (fun _ => false)
    exact (parity_false ys).symm
  | cons x xs ih =>
    change bx (parity ys (f x)) (parity xs (fun a => parity ys (f a))) =
      parity ys (fun b => bx (f x b) (parity xs (fun a => f a b)))
    rw [ih]
    exact (parity_xor ys (f x) (fun b => parity xs (fun a => f a b))).symm

/-- Arbitrary rectangular binary observer; no invertibility assumption. -/
theorem adjoint {A B : Type} (rows : List A) (cols : List B)
    (T : A → B → Bool) (m : A → Bool) (v : B → Bool) :
    parity rows (fun i => m i && parity cols (fun j => T i j && v j)) =
      parity cols (fun j => v j && parity rows (fun i => T i j && m i)) := by
  calc
    _ = parity rows (fun i => parity cols (fun j => m i && (T i j && v j))) := by
      apply parity_congr
      intro i
      exact parity_and cols (m i) (fun j => T i j && v j)
    _ = parity cols (fun j => parity rows (fun i => m i && (T i j && v j))) :=
      parity_swap rows cols (fun i j => m i && (T i j && v j))
    _ = parity cols (fun j => parity rows (fun i => v j && (T i j && m i))) := by
      apply parity_congr
      intro j
      apply parity_congr
      intro i
      exact mul_swap (m i) (T i j) (v j)
    _ = _ := by
      apply parity_congr
      intro j
      exact (parity_and rows (v j) (fun i => T i j && m i)).symm

def systematic (r tail : Nat) (seed : Nat → Bool) (i j : Nat) : Bool :=
  if j < r then i == j else seed (i + tail - 1 - (j-r))

/-- Actual 58x62 systematic Toeplitz shape of the 613-paid donor. -/
theorem toeplitz_58_62 (seed m v : Nat → Bool) :
    parity (List.range 58) (fun i => m i &&
      parity (List.range 62) (fun j => systematic 58 4 seed i j && v j)) =
    parity (List.range 62) (fun j => v j &&
      parity (List.range 58) (fun i => systematic 58 4 seed i j && m i)) :=
  adjoint (List.range 58) (List.range 62) (systematic 58 4 seed) m v

theorem shared_phase {A : Type} (xs : List A) (a b : Bool) (m l : A → Bool) :
    parity xs (fun i => (a && b) && (m i && l i)) =
      ((a && b) && parity xs (fun i => m i && l i)) :=
  (parity_and xs (a && b) (fun i => m i && l i)).symm

theorem temporal_phase_bridge (a b c t m : Bool) :
    bx (m && t && c) (m && bx t (a && b) && c) = (m && a && b && c) := by
  cases a <;> cases b <;> cases c <;> cases t <;> cases m <;> decide

theorem hmr_zero_output (m a b : Bool) :
    bx (m && a && b) (m && a && b) = false := by
  cases m <;> cases a <;> cases b <;> decide

theorem nested_free_debt (x y z : Bool) (hxy : (x && y) = x)
    (hyz : (y && z) = y) :
    x = bx y (y && bx x z) := by
  cases x <;> cases y <;> cases z <;> simp_all [bx]

theorem nonlinear_toggle (a b da db : Bool) :
    bx (a && b) ((bx a da) && (bx b db)) =
      bx (bx (a && db) (b && da)) (da && db) := by
  cases a <;> cases b <;> cases da <;> cases db <;> decide

/-- A four-product dependency can be transported to three directions
    pointwise. It is NOT a proof that the three differences are products. -/
theorem four_to_three (p q r s a b c : Bool) :
    bx (bx (p && a) (q && b)) (bx (r && c) (s && bx (bx a b) c)) =
    bx (bx (bx p s && a) (bx q s && b)) (bx r s && c) := by
  cases p <;> cases q <;> cases r <;> cases s <;>
    cases a <;> cases b <;> cases c <;> decide

theorem masked_product (g a b p t : Bool)
    (h : (g && (a && b)) = (g && p)) :
    (g && bx t (a && b)) = (g && bx t p) := by
  cases g <;> cases a <;> cases b <;> cases p <;> cases t <;> simp_all [bx]

theorem zero_projection (a b z : Bool) (h : z = false) :
    ((a && b) && z) = false := by
  subst z
  cases a <;> cases b <;> rfl

theorem detector_cost :
    2*(96+96+36+36) = (528 : Nat) ∧
    528+58-2+29 = (613 : Nat) ∧
    2*(528+58-2)+29 = (1197 : Nat) := by decide

#print axioms parity_congr
#print axioms parity_xor
#print axioms parity_and
#print axioms parity_swap
#print axioms adjoint
#print axioms toeplitz_58_62
#print axioms shared_phase
#print axioms temporal_phase_bridge
#print axioms hmr_zero_output
#print axioms nested_free_debt
#print axioms nonlinear_toggle
#print axioms four_to_three
#print axioms masked_product
#print axioms zero_projection
#print axioms detector_cost

end StrictFusion
