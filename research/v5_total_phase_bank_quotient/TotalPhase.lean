import Std

namespace V5TotalPhase

def ledger : List Bool → Bool
  | [] => false
  | x :: xs => x ^^ ledger xs

theorem xor_interchange (a b c d : Bool) :
    ((a ^^ b) ^^ (c ^^ d)) = ((a ^^ c) ^^ (b ^^ d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

/-- Measurement histories are fixed for this theorem, not resampled. -/
theorem hmr_difference (m x d : Bool) :
    ((m && x) ^^ (m && (x ^^ d))) = (m && d) := by
  cases m <;> cases x <;> cases d <;> decide

theorem cz_difference (x y dx dy : Bool) :
    ((x && y) ^^ ((x ^^ dx) && (y ^^ dy))) =
      (((dx && y) ^^ (x && dy)) ^^ (dx && dy)) := by
  cases x <;> cases y <;> cases dx <;> cases dy <;> decide

theorem ideal_transport (a b x : Bool) :
    ((a && x) ^^ (a && (x ^^ (a && b)))) = (a && b) := by
  cases a <;> cases b <;> cases x <;> decide

theorem ideal_absorb (a b x y : Bool) :
    (((a && b) && x) ^^ ((a && b) && y)) =
      ((a && b) && (x ^^ y)) := by
  cases a <;> cases b <;> cases x <;> cases y <;> decide

/-- Clean product + HMR and its matching CZ correction; phase is restored. -/
theorem hmr_cancel (a b m phase : Bool) :
    ((phase ^^ (m && (a && b))) ^^ (m && a && b)) = phase := by
  cases a <;> cases b <;> cases m <;> cases phase <;> decide

/-- The physical CCX, CCZ, HMR, conditional-CZ quadruple has a quartic
    phase in the clean temporary model; HMR debt is canceled, not ignored. -/
theorem quartic_phase (a b c d m phase : Bool) :
    (((phase ^^ ((a && b) && c && d)) ^^
        (m && (a && b))) ^^ (m && a && b)) =
      (phase ^^ (a && b && c && d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;>
    cases m <;> cases phase <;> decide

theorem phase_pair_share (p x y u v g h : Bool) :
    ((g && p && x && u) ^^ (h && p && y && v)) =
      (p && ((g && x && u) ^^ (h && y && v))) := by
  cases p <;> cases x <;> cases y <;> cases u <;>
    cases v <;> cases g <;> cases h <;> decide

/-- Elementary invertible row operation leaves the zero test unchanged. -/
theorem zero_test_row_add (x y : Bool) :
    ((!x) && (!y)) = ((!x) && (!(x ^^ y))) := by
  cases x <;> cases y <;> decide

theorem zero_test_row_swap (x y : Bool) :
    ((!x) && (!y)) = ((!y) && (!x)) := by
  cases x <;> cases y <;> decide

/-- Parity of selected coordinates, where coordinates may repeat. -/
def dot (x : Nat → Bool) : List Nat → Bool
  | [] => false
  | i :: is => x i ^^ dot x is

theorem dot_transport (x d : Nat → Bool) (is : List Nat) :
    dot (fun i => x i ^^ d i) is = (dot x is ^^ dot d is) := by
  induction is with
  | nil => rfl
  | cons i is ih =>
    simp only [dot]
    rw [ih]
    exact xor_interchange (x i) (d i) (dot x is) (dot d is)

theorem invariant_parity (x d : Nat → Bool) (is : List Nat)
    (h : dot d is = false) :
    dot (fun i => x i ^^ d i) is = dot x is := by
  rw [dot_transport, h]
  cases dot x is <;> decide

theorem ledger_transport (xs : List (Bool × Bool)) :
    ledger (xs.map (fun p => p.1 ^^ p.2)) =
      (ledger (xs.map Prod.fst) ^^ ledger (xs.map Prod.snd)) := by
  induction xs with
  | nil => rfl
  | cons p ps ih =>
    simp only [List.map_cons, ledger]
    rw [ih]
    exact xor_interchange p.1 p.2
      (ledger (ps.map Prod.fst)) (ledger (ps.map Prod.snd))

theorem aggregate_debt_zero (xs : List (Bool × Bool))
    (h : ledger (xs.map Prod.snd) = false) :
    ledger (xs.map (fun p => p.1 ^^ p.2)) = ledger (xs.map Prod.fst) := by
  rw [ledger_transport, h]
  cases ledger (xs.map Prod.fst) <;> decide

/-- Only the abstract paid count of two clean 12-bit phase tests.
    Admission still requires a physical common-parity seam. -/
theorem shared_cost (k : Nat) (hk : 2 ≤ k) (hk' : k ≤ 12) :
    ((k - 1) + 2 * (12 - k)) + (k - 1) = 22 ∧
    ((k - 1) + 2 * (12 - k)) < 22 := by
  omega

#print axioms xor_interchange
#print axioms hmr_difference
#print axioms cz_difference
#print axioms ideal_transport
#print axioms ideal_absorb
#print axioms hmr_cancel
#print axioms quartic_phase
#print axioms phase_pair_share
#print axioms zero_test_row_add
#print axioms zero_test_row_swap
#print axioms dot_transport
#print axioms invariant_parity
#print axioms ledger_transport
#print axioms aggregate_debt_zero
#print axioms shared_cost

end V5TotalPhase
