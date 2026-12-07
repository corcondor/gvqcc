import Std

namespace QV2.ThreeRotations

-- Score order and strict tie-breaking used by the three-frame selector.
def selectedScore (s0 s127 s1365 : Nat) : Nat :=
  let first := if s0 < s127 then s127 else s0
  if first < s1365 then s1365 else first

theorem selected_dominates (a b c : Nat) :
    a ≤ selectedScore a b c ∧ b ≤ selectedScore a b c ∧ c ≤ selectedScore a b c := by
  simp only [selectedScore]
  split <;> split <;> omega

def selectFlags (a b c : Nat) : Bool × Bool :=
  let firstWins := decide (a < b)
  let first := if firstWins then b else a
  let secondWins := decide (first < c)
  (firstWins && !secondWins, secondWins)

theorem mutually_exclusive (a b c : Nat) :
    ((selectFlags a b c).1 && (selectFlags a b c).2) = false := by
  simp only [selectFlags]
  cases decide (a < b) <;> simp

-- Appending a lower-order bit is exactly one comparison step in the
-- emitted high-to-low loop. This also certifies its equality flag.
def bitValue (b : Bool) : Nat := if b then 1 else 0

theorem compare_step (a b : Nat) (x y : Bool) :
    (2*a + bitValue x < 2*b + bitValue y ↔
      a < b ∨ (a = b ∧ x = false ∧ y = true)) ∧
    (2*a + bitValue x = 2*b + bitValue y ↔ a = b ∧ x = y) := by
  cases x <;> cases y <;> simp [bitValue] <;> omega

-- A nonzero error at exponent p shifts by k. The j-th syndrome
-- monomial picks up the exponent j*k, independent of its location.
theorem syndrome_exponent_shift (v j p k : Nat) :
    (v + j * (p + k)) % 4095 = (v + j * p + j * k) % 4095 := by
  rw [Nat.mul_add, Nat.add_assoc]

-- Concrete polynomial basis used by the KMB generator. A left shift
-- multiplies by the class of X modulo X^12 + X^6 + X^4 + X + 1.
def timesAlpha (a : Nat) : Nat :=
  let shifted := a * 2
  if shifted < 4096 then shifted else shifted ^^^ 0x1053

def alphaPower : Nat → Nat
  | 0 => 1
  | n+1 => timesAlpha (alphaPower n)

set_option maxRecDepth 24000 in
set_option maxHeartbeats 2000000 in
theorem generator_order_checks :
    alphaPower 4095 = 1 ∧ alphaPower 1365 ≠ 1 ∧ alphaPower 819 ≠ 1 ∧
    alphaPower 585 ≠ 1 ∧ alphaPower 315 ≠ 1 := by
  cbv

-- Rotate the public dual mask in the same coordinate frame as the points.
def rotated {α : Type} (m : Nat → α) (k p : Nat) : α := m ((p + (4095-k)) % 4095)

theorem lookup_at_shifted {α : Type} (m : Nat → α) (p k : Nat) (hk : k ≤ 4095) :
    rotated m k ((p+k) % 4095) = m (p % 4095) := by
  unfold rotated
  congr 1
  omega

-- The individual binary pairings can be arbitrary. This covers the
-- bitwise dot product used for a symbol and its 12-bit dual mask.
def oraclePhase {α β : Type} (pair : β → α → Bool) (m : Nat → α) :
    List (Nat × β) → Bool
  | [] => false
  | (p,v)::tail => Bool.xor (pair v (m (p % 4095))) (oraclePhase pair m tail)

def movePoints {β : Type} (k : Nat) (xs : List (Nat × β)) : List (Nat × β) :=
  xs.map (fun pv => ((pv.1+k) % 4095, pv.2))

theorem dual_phase_invariant {α β : Type} (pair : β → α → Bool) (m : Nat → α)
    (xs : List (Nat × β)) (k : Nat) (hk : k ≤ 4095) :
    oraclePhase pair (rotated m k) (movePoints k xs) = oraclePhase pair m xs := by
  induction xs with
  | nil => rfl
  | cons pv tail ih =>
    rcases pv with ⟨p,v⟩
    simp only [movePoints, List.map_cons] at *
    simp only [oraclePhase, Nat.mod_mod]
    rw [lookup_at_shifted m p k hk, ih]

-- The unchanged coordinates contribute equally to the full pairing.
-- On the affected coordinates, transposition interchanges CX endpoints.
theorem cx_pairing (a b u v : Bool) :
    Bool.xor (a && u) (Bool.xor b a && v) =
    Bool.xor (a && Bool.xor u v) (b && v) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

-- If each edge is paired with its transpose, dualizing a schedule
-- reverses the edge order. This is independent of the selected grouping.
theorem transpose_schedule {Q E : Type}
    (pair : Q → Q → Bool) (act adj : Q → E → Q)
    (hedge : ∀ x e y, pair (act x e) y = pair x (adj y e))
    (edges : List E) (x y : Q) :
    pair (edges.foldl act x) y = pair x (edges.foldr (fun e z => adj z e) y) := by
  induction edges generalizing x with
  | nil => rfl
  | cons e edges ih =>
    simp only [List.foldl_cons, List.foldr_cons]
    rw [ih, hedge]

-- The planner uses a zero test on each complete residual word.
-- A within-word XOR cannot change it, including in the presence
-- of unchanged bits summarized by 'rest'.
theorem within_word_nonzero (src dst rest : Bool) :
    (src || Bool.xor dst src || rest) = (src || dst || rest) := by
  cases src <;> cases dst <;> cases rest <;> decide

#print axioms within_word_nonzero
#print axioms generator_order_checks
#print axioms cx_pairing
#print axioms transpose_schedule
#print axioms selected_dominates
#print axioms compare_step
#print axioms mutually_exclusive
#print axioms syndrome_exponent_shift
#print axioms dual_phase_invariant

end QV2.ThreeRotations
