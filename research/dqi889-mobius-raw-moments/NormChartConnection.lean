import Init.Omega

namespace NormChartConnection

def maskPhase : List (Bool × Bool × Bool) → (Bool → Bool) → Bool
  | [], _ => false
  | (member, amplitude, mask) :: tail, select =>
    (select member && amplitude && mask) ^^ maskPhase tail select

/-- A public partition of the mask gives the XOR of the two character phases. -/
theorem mask_partition (rows : List (Bool × Bool × Bool)) :
    maskPhase rows (fun _ => true) =
      (maskPhase rows id ^^ maskPhase rows not) := by
  induction rows with
  | nil => rfl
  | cons row tail ih =>
    rcases row with ⟨member, amplitude, mask⟩
    simp only [maskPhase, ih]
    generalize maskPhase tail id = a
    generalize maskPhase tail not = b
    cases member <;> cases amplitude <;> cases mask <;> cases a <;> cases b <;> rfl

/-- Two conditional bit inversions park one public mask bit in a clean bit. -/
theorem mask_transfer (mask : Bool) :
    let saved := false ^^ mask
    let absent := mask ^^ saved
    let restored := absent ^^ saved
    (absent, saved, restored, saved ^^ restored) = (false, mask, mask, false) := by
  cases mask <;> rfl

/-- Exactly one local implementation contributes its parity on each input. -/
theorem local_dispatch (four direct quartic ideal : Bool)
    (h₁ : four = true → quartic = ideal)
    (h₂ : four = false → direct = ideal) :
    ((!four && direct) ^^ (four && quartic)) = ideal := by
  cases four
  · simpa using h₂ rfl
  · simpa using h₁ rfl

theorem chart_indices (i u : Nat) (iBound : i < 4095) (uBound : u < 63) :
    i % 63 = u ↔ ∃ j < 65, i = u + 63*j := by
  constructor
  · intro h
    exact ⟨i/63, by omega, by omega⟩
  · rintro ⟨j, jBound, h⟩
    omega

end NormChartConnection
