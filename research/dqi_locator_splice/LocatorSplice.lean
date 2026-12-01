import Std
set_option warningAsError true
namespace LocatorSplice

def bx := Bool.xor

/-- For any temporary AND, HMR's phase and its correction cancel. -/
theorem cleanup (a b m p : Bool) :
    bx (bx p (m && (a && b))) (m && a && b) = p := by
  cases a <;> cases b <;> cases m <;> cases p <;> decide

theorem clean_dummy (m p : Bool) : bx p (m && false) = p := by
  cases m <;> cases p <;> decide

def product (xs : List Bool) : Bool := xs.foldl (· && ·) true
def zeroTest (xs : List Bool) : Bool := product (xs.map (! ·))
def phaseTerm (g a : Bool) (xs : List Bool) : Bool :=
  g && a && zeroTest xs

theorem phase_difference (p f : Bool) : bx (bx p f) p = f := by
  cases p <;> cases f <;> decide

theorem guarded_difference (p g a : Bool) (xs : List Bool) :
    bx (bx p (phaseTerm g a xs)) p = phaseTerm g a xs :=
  phase_difference p (phaseTerm g a xs)

def parity : List Bool → Bool
  | [] => false
  | x::xs => bx x (parity xs)

theorem xor_rearrange (a b c d : Bool) :
    bx (bx a b) (bx c d) = bx (bx a c) (bx b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem aggregate_difference (xs ys : List Bool) (h : xs.length = ys.length) :
    bx (parity xs) (parity ys) =
      parity ((xs.zip ys).map (fun p => bx p.1 p.2)) := by
  induction xs generalizing ys with
  | nil =>
    cases ys with
    | nil => rfl
    | cons y ys => simp at h
  | cons x xs ih =>
    cases ys with
    | nil => simp at h
    | cons y ys =>
      simp only [List.length_cons] at h
      have hh : xs.length = ys.length := by omega
      change bx (bx x (parity xs)) (bx y (parity ys)) =
        bx (bx x y) (parity ((xs.zip ys).map (fun p => bx p.1 p.2)))
      rw [xor_rearrange, ih ys hh]

theorem cx_inverse (x y : Bool) : bx x (bx x y) = y := by
  cases x <;> cases y <;> decide

theorem x_inverse (x : Bool) : !(!x) = x := by
  cases x <;> decide

theorem swap_inverse (x y : Bool) :
    Prod.swap (Prod.swap (x,y)) = (x,y) := rfl

/-- Reversible chart rows are interpreted as transformations with explicit
    inverse; folding a sequence and its inverse restores arbitrary state. -/
theorem undo_chain {α : Type} (f g : α → α) (u v : α → α)
    (hf : ∀ x, u (f x) = x) (hg : ∀ x, v (g x) = x) (x : α) :
    u (v (g (f x))) = x := by rw [hg, hf]

theorem physical_counts :
    4025 * 11 = (44275 : Nat) ∧
    4025 * 10 = (40250 : Nat) ∧
    4025 * (55-10) = (181125 : Nat) ∧
    317958 - 44275 = (273683 : Nat) ∧
    498765929 - 181125 = (498584804 : Nat) := by decide

theorem command_budget :
    498584804 + 3650728 > (499000000 : Nat) ∧
    498584804 + 3650728 - 499000000 = (3235532 : Nat) := by decide

theorem affine_rank_bound (rank n clean : Nat)
    (h : rank + clean ≤ n) : clean ≤ n-rank := by omega

theorem observed_rank :
    900 - 890 = (10 : Nat) ∧ 60 > (10 : Nat) := by decide

theorem mean_budget_scaled :
    22619267 + 22619212 + 22618365 = (67856844 : Nat) ∧
    27930*1536 = (42900480 : Nat) := by decide

#print axioms cleanup
#print axioms clean_dummy
#print axioms phase_difference
#print axioms guarded_difference
#print axioms xor_rearrange
#print axioms aggregate_difference
#print axioms cx_inverse
#print axioms x_inverse
#print axioms swap_inverse
#print axioms undo_chain
#print axioms physical_counts
#print axioms command_budget
#print axioms affine_rank_bound
#print axioms observed_rank
#print axioms mean_budget_scaled
end LocatorSplice
