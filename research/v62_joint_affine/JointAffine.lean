import Std
set_option warningAsError true
namespace JointAffine

-- Exact Boolean affine rules over both classical and quantum basis coordinates.
theorem parity_pair (x y a b : Bool) :
    ((x ^^ a) ^^ b, (y ^^ a) ^^ b) =
    (x ^^ (a ^^ b), y ^^ (a ^^ b)) := by
  cases x <;> cases y <;> cases a <;> cases b <;> decide

theorem negative_guard (x a : Bool) :
    (x ^^ !a) = ((x ^^ true) ^^ a) := by
  cases x <;> cases a <;> decide

theorem xor_cancel (x a : Bool) : ((x ^^ a) ^^ a) = x := by
  cases x <;> cases a <;> decide

theorem reset_overwrites (x a b : Bool) :
    (if b then true else false) = (if b then true else (x ^^ a) && false) := by
  cases x <;> cases a <;> cases b <;> decide

def broadcast (p : Bool) (xs : List Bool) : List Bool :=
  xs.map (fun x => x ^^ p)

theorem shared_parity (a b : Bool) (xs : List Bool) :
    broadcast b (broadcast a xs) = broadcast (a ^^ b) xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [broadcast, List.map_cons] at *
    rw [ih]
    cases x <;> cases a <;> cases b <;> rfl

theorem guarded_shared_parity (g a b : Bool) (xs : List Bool) :
    (if g then broadcast b (broadcast a xs) else xs) =
    (if g then broadcast (a ^^ b) xs else xs) := by
  rw [shared_parity]

theorem shared_cost (n : Nat) (h : 4 ≤ n) :
    3 + n < 2*n := by omega

-- Data flow projection. Private bits are not public register outputs.
abbrev State := Nat → Bool
def setBit (s : State) (k : Nat) (v : Bool) : State :=
  fun i => if i = k then v else s i
def agree (live : Nat → Prop) (a b : State) : Prop :=
  ∀ i, live i → a i = b i

theorem dead_write (live : Nat → Prop) (s : State) (k : Nat) (v : Bool)
    (h : ¬ live k) : agree live (setBit s k v) s := by
  intro i hi
  have hk : i ≠ k := by
    intro e
    exact h (e ▸ hi)
  simp [setBit, hk]

theorem overwrite_erases_old (s : State) (k : Nat) (a b : Bool) :
    setBit (setBit s k a) k b = setBit s k b := by
  funext i
  by_cases h : i = k <;> simp [setBit, h]

theorem join_live_left (l r : Nat → Prop) (a b : State)
    (h : agree (fun i => l i ∨ r i) a b) : agree l a b := by
  intro i hi
  exact h i (Or.inl hi)

theorem join_live_right (l r : Nat → Prop) (a b : State)
    (h : agree (fun i => l i ∨ r i) a b) : agree r a b := by
  intro i hi
  exact h i (Or.inr hi)

theorem scope_continuation (g : Bool) (f f' : State → State)
    (s t : State) (live : Nat → Prop)
    (ha : agree live (f s) (f' t)) (hi : agree live s t) :
    agree live (if g then f s else s) (if g then f' t else t) := by
  cases g
  · exact hi
  · exact ha

-- Dirty pivot is restored; both recipients receive exactly the shared parity.
theorem dirty_pivot (p a x y : Bool) :
    (((p ^^ a) ^^ a), x ^^ (p ^^ a), y ^^ (p ^^ a)) =
    (p, (x ^^ p) ^^ a, (y ^^ p) ^^ a) := by
  cases p <;> cases a <;> cases x <;> cases y <;> decide

theorem linear_delta (a b u v : Bool) :
    ((a ^^ u) ^^ (b ^^ v)) = ((a ^^ b) ^^ (u ^^ v)) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

theorem nonlinear_delta (a b u v : Bool) :
    (((a ^^ u) && (b ^^ v)) ^^ (a && b)) =
    (((a && v) ^^ (b && u)) ^^ (u && v)) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

theorem hmr_debt (p m a b : Bool) :
    ((p ^^ (m && (a && b))) ^^ (m && a && b)) = p := by
  cases p <;> cases m <;> cases a <;> cases b <;> decide

theorem measured_counts :
    498903339 - 304646 - 1456635 = (497142058 : Nat) ∧
    497142058 - 439130 = 496702928 ∧
    498903339 - 496702928 = 2200411 ∧
    499000000 - 496702928 = 2297072 ∧
    13227566 - 11770931 = 1456635 := by decide

#print axioms parity_pair
#print axioms negative_guard
#print axioms xor_cancel
#print axioms reset_overwrites
#print axioms shared_parity
#print axioms guarded_shared_parity
#print axioms shared_cost
#print axioms dead_write
#print axioms overwrite_erases_old
#print axioms join_live_left
#print axioms join_live_right
#print axioms scope_continuation
#print axioms dirty_pivot
#print axioms linear_delta
#print axioms nonlinear_delta
#print axioms hmr_debt
#print axioms measured_counts

/-- Keep all old candidates; admit a new candidate only if its exact public
objective is strictly better. This is an objective law, not a theorem that
the objective equals the complete decoder's paid cost. -/
def admit (old next : Nat) : Nat := if old < next then next else old
def admitAll (old : Nat) (xs : List Nat) : Nat :=
  xs.foldl admit old
theorem admit_nondecreasing (old next : Nat) : old ≤ admit old next := by
  unfold admit
  split <;> omega

theorem portfolio_extension (old : Nat) (xs : List Nat) :
    old ≤ admitAll old xs := by
  unfold admitAll
  induction xs generalizing old with
  | nil => exact Nat.le_refl old
  | cons x xs ih =>
    change old ≤ xs.foldl admit (admit old x)
    exact Nat.le_trans (admit_nondecreasing old x) (ih (admit old x))

theorem portfolio_measured_counts :
    500737598 - 304762 - 1469651 - 439130 = (498524055 : Nat) ∧
    499000000 - 498524055 = 475945 ∧
    161837200 - 161837189 = 11 ∧
    161845427 - 161845416 = 11 ∧
    498903339 - 498524055 = 379284 := by decide

#print axioms admit_nondecreasing
#print axioms portfolio_extension
#print axioms portfolio_measured_counts
end JointAffine
