import Std

set_option autoImplicit false

namespace DqiProfileDispatch

def nonzeroScaler {F : Type} [OfNat F 0] [OfNat F 1] [DecidableEq F]
    (d reciprocal : F) : F :=
  if d = 0 then 1 else reciprocal

theorem scale_roundtrip {F : Type} [OfNat F 0] [OfNat F 1] [Mul F] [DecidableEq F]
    (a d di : F) (assoc : ∀ x y z : F, (x * y) * z = x * (y * z))
    (mulOne : ∀ x : F, x * 1 = x) (pairZero : d = 0 ↔ di = 0)
    (inverse : d ≠ 0 → d * di = 1) :
    (a * nonzeroScaler d d) * nonzeroScaler di di = a := by
  by_cases hz : d = 0
  · simp [nonzeroScaler, hz, pairZero.mp hz, mulOne]
  · have hiz : di ≠ 0 := fun hi => hz (pairZero.mpr hi)
    simp [nonzeroScaler, hz, hiz, assoc, inverse hz, mulOne]

theorem old_word_debt (old reconstructed coin : Bool) (h : reconstructed = old) :
    (old && coin) ^^ (reconstructed && coin) = false := by
  cases h
  cases old <;> cases coin <;> decide

theorem and_debt (left right coin : Bool) :
    ((left && right) && coin) ^^ (coin && left && right) = false := by
  cases left <;> cases right <;> cases coin <;> decide

def activePhase (regularPhase leafPhase gapPhase isLeaf isGap : Bool) : Bool :=
  (((true ^^ isLeaf ^^ isGap) && regularPhase) ^^ (isLeaf && leafPhase)) ^^
    (isGap && gapPhase)

theorem active_phase_correct (regularPhase leafPhase gapPhase isLeaf isGap : Bool)
    (exclusive : (isLeaf && isGap) = false) :
    activePhase regularPhase leafPhase gapPhase isLeaf isGap =
      if isLeaf then leafPhase else if isGap then gapPhase else regularPhase := by
  cases isLeaf <;> cases isGap <;> cases regularPhase <;>
    cases leafPhase <;> cases gapPhase <;> simp_all [activePhase]

def hmrGuardPaid (b runs : Nat) : Nat := (b - 1) * runs

def scanPaid (b : Nat) (selected : Bool) : Nat :=
  (2 ^ b - 1) * (if selected then b else b - 1)

def internalScaleWords : Nat → Nat
  | 0 => 0
  | t + 1 => internalScaleWords t + (2 * (t + 2) + 1)

theorem internal_scale_count (t : Nat) : internalScaleWords t = t * t + 4 * t := by
  induction t with
  | zero => decide
  | succ t ih =>
    simp only [internalScaleWords, ih, Nat.add_mul, Nat.mul_add,
               Nat.one_mul, Nat.mul_one]
    omega

theorem measured_paid :
    298473 + 2 * hmrGuardPaid 12 49 = 299551 ∧
    2 * (6174 + 7988 + 121079 + 13667 + 35357) + 3 * scanPaid 12 true = 515950 ∧
    515950 - (121079 + 7988 - 124665) = 511548 ∧
    315000 ≤ 511548 - 3 * scanPaid 12 true ∧
    299551 + 2 * 7724 < 315000 ∧
    315000 ≤ 299551 + 2 * 7725 := by
  decide

end DqiProfileDispatch

#print axioms DqiProfileDispatch.scale_roundtrip
#print axioms DqiProfileDispatch.old_word_debt
#print axioms DqiProfileDispatch.and_debt
#print axioms DqiProfileDispatch.active_phase_correct
#print axioms DqiProfileDispatch.internal_scale_count
#print axioms DqiProfileDispatch.measured_paid
