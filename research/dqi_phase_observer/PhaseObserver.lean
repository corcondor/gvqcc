import Std

namespace GVQCC.PhaseObserver

/-- Exact Boolean phase difference of a controlled bilinear observation,
    including the cross term. -/
theorem cz_difference (m a b da db : Bool) :
    ((m && (a ^^ da) && (b ^^ db)) ^^ (m && a && b)) =
      (m && ((da && b) ^^ (a && db) ^^ (da && db))) := by
  cases m <;> cases a <;> cases b <;> cases da <;> cases db <;> rfl

theorem hmr_difference (m x d : Bool) :
    ((m && (x ^^ d)) ^^ (m && x)) = (m && d) := by
  cases m <;> cases x <;> cases d <;> rfl

theorem hmr_reset (x d : Bool) :
    (if (x ^^ d) then false else false) = (if x then false else false) := by
  cases x <;> cases d <;> rfl

/-- One consumed product, with the exact idempotence relation p*p=p. -/
theorem product_difference (m a b p u v : Bool) :
    ((m && (a ^^ (p && u)) && (b ^^ (p && v))) ^^ (m && a && b)) =
      (p && m && ((u && b) ^^ (v && a) ^^ (u && v))) := by
  cases m <;> cases a <;> cases b <;> cases p <;> cases u <;> cases v <;> rfl

def parity (xs : List Bool) : Bool := xs.foldr Bool.xor false

theorem and_parity (p : Bool) (xs : List Bool) :
    (p && parity xs) = parity (xs.map (fun x => p && x)) := by
  induction xs with
  | nil => cases p <;> rfl
  | cons a xs ih =>
    change (p && (a ^^ parity xs)) = ((p && a) ^^ parity (xs.map (fun x => p && x)))
    rw [← ih]
    cases p <;> cases a <;> cases parity xs <;> rfl

theorem phase_tensor_row (a b : Bool) (xs : List Bool) :
    parity (xs.map (fun x => a && b && x)) = (a && b && parity xs) :=
  (and_parity (a && b) xs).symm

theorem transpose_cx (a b x y : Bool) :
    ((a && x) ^^ (b && (y ^^ x))) =
      (((a ^^ b) && x) ^^ (b && y)) := by
  cases a <;> cases b <;> cases x <;> cases y <;> rfl

/-- Classical coefficients alone justify omitting a paid cubic phase;
    no sampling or predicate on the quantum input. -/
theorem guard_zero (a b z c : Bool) (h : c = false → z = false) :
    (a && b && z) = (c && a && b && z) := by
  cases c <;> cases a <;> cases b <;> cases z <;> simp_all

theorem lower_degree (a b : Bool) :
    (a && b && (a ^^ b)) = false := by
  cases a <;> cases b <;> rfl

theorem exclusive_pool (g h x y : Bool) (disj : (g && h) = false) :
    ((g && x) ^^ (h && y)) = ((g || h) && (if g then x else y)) := by
  cases g <;> cases h <;> cases x <;> cases y <;> simp_all

#print axioms cz_difference
#print axioms hmr_difference
#print axioms hmr_reset
#print axioms product_difference
#print axioms and_parity
#print axioms phase_tensor_row
#print axioms transpose_cx
#print axioms guard_zero
#print axioms lower_degree
#print axioms exclusive_pool
end GVQCC.PhaseObserver
