import Std
import Lean

namespace ProjectiveMaskShortening

-- The odd Frobenius shift 5 alone covers a 1156-element interval.
theorem interval_decomposition (n : Nat) (h : n ≤ 1155) :
    ∃ j l : Nat, j ≤ 35 ∧ l ≤ 35 ∧ n = j + 32*l := by
  by_cases hn : n < 1120
  · refine ⟨n % 32, n / 32, ?_, ?_, ?_⟩ <;> omega
  · refine ⟨n - 1120, 35, ?_, ?_, ?_⟩ <;> omega

def separated (x : Nat) : Bool :=
  (List.range 12).any (fun s =>
    let t := (x * 2^s) % 1365
    decide (208 < t ∧ t < 1157))

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem orbit_certificate :
    (List.range 1365).all (fun x => (x == 0) || separated x) = true := by
  decide

theorem short_arc_diameter (a b : Nat) (ha : a ≤ 208) (hb : b ≤ 208) :
    a ≤ b + 208 ∧ b ≤ a + 208 := by omega

-- Conditional on the linear-algebra dimension bound, at least one check survives.
theorem residual_dimension (k r : Nat) (hk : k < 250) (hr : r ≤ k) :
    0 < 250 - r := by omega

-- A relation replaces the pivot product by a parity accumulator.
-- The same local HMR phase correction is valid for either measurement outcome.
theorem pivot_value_phase (a p m : Bool) (h : Bool.xor a p = false) :
    a = p ∧ (m && a) = (m && p) := by
  cases a <;> cases p <;> cases m <;> simp_all [Bool.xor]

def parity : List Bool → Bool
  | [] => false
  | x :: xs => Bool.xor x (parity xs)

theorem hmr_parity_debt (xs : List Bool) (m : Bool) :
    (m && parity xs) = parity (xs.map (fun x => m && x)) := by
  induction xs with
  | nil => cases m <;> rfl
  | cons x xs ih =>
    simp only [parity, List.map_cons]
    rw [← ih]
    cases x <;> cases m <;> cases parity xs <;> rfl

#print axioms interval_decomposition
#print axioms orbit_certificate
#print axioms short_arc_diameter
#print axioms residual_dimension
#print axioms pivot_value_phase
#print axioms hmr_parity_debt

end ProjectiveMaskShortening
