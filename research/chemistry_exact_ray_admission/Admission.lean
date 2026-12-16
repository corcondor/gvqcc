import Std
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace ChemistryRayAdmission

-- Coefficients in Z[z]/(z^64+1), extended anti-periodically to 128.
-- A factor (w,false) is 2 cos(pi*w/64); (w,true) is 2 sin(pi*w/64).
def coeff : List (Nat × Bool) → Nat → Int
  | [], k => if k % 128 = 0 then 1 else if k % 128 = 64 then -1 else 0
  | (w, s) :: ws, k =>
    if s then coeff ws ((k+32+128-w)%128) - coeff ws ((k+32+w)%128)
    else coeff ws ((k+128-w)%128) + coeff ws ((k+w)%128)

-- Extracted coordinate paths of length 7 from the actual two rejected tapes'
-- decoded Givens angle tables. These are two explicit counterexample witnesses,
-- not a formal theorem about the full KMB parser or the floating point verifier.
def weightedOld2 : List (Nat × Bool) := [(109,true),(46,false),(25,true),(107,false),(58,false),(122,false),(9,true)]
def weightedNew2 : List (Nat × Bool) := [(109,true),(46,false),(25,true),(107,false),(58,false),(122,false),(11,true)]
def weighted0 : List (Nat × Bool) := [(109,false),(112,false),(23,false),(103,false),(3,false),(5,false),(113,false)]
def centralOld2 : List (Nat × Bool) := [(120,true),(45,false),(17,true),(12,false),(61,false),(13,false),(12,true)]
def centralNew2 : List (Nat × Bool) := [(120,true),(45,false),(17,true),(12,false),(61,false),(13,false),(14,true)]
def central0 : List (Nat × Bool) := [(120,false),(118,false),(104,false),(105,false),(20,false),(116,false),(105,false)]

theorem weighted_coefficients : coeff weightedOld2 2 = -2 ∧ coeff weightedNew2 2 = -1 ∧ coeff weighted0 2 = -1 := by decide
theorem central_coefficients : coeff centralOld2 0 = 0 ∧ coeff centralNew2 0 = -4 ∧ coeff central0 0 = -2 := by decide
theorem weighted_no_common_sign :
    ¬ ((coeff weightedOld2 2 = coeff weightedNew2 2 ∧ coeff weighted0 2 = coeff weighted0 2) ∨
      (coeff weightedOld2 2 = -coeff weightedNew2 2 ∧ coeff weighted0 2 = -coeff weighted0 2)) := by decide
theorem central_no_common_sign :
    ¬ ((coeff centralOld2 0 = coeff centralNew2 0 ∧ coeff central0 0 = coeff central0 0) ∨
      (coeff centralOld2 0 = -coeff centralNew2 0 ∧ coeff central0 0 = -coeff central0 0)) := by decide

def bx (a b : Bool) : Bool := !(a == b)
theorem transport_residual (y v p q : Bool) :
    bx (bx y (v && p)) (bx y (v && q)) = (v && bx p q) := by
  cases y <;> cases v <;> cases p <;> cases q <;> decide

theorem phase_residual (m p q : Bool) :
    bx (m && p) (m && q) = (m && bx p q) := by
  cases m <;> cases p <;> cases q <;> decide

theorem screened_exact_admission (sketch residual : Bool) :
    (sketch && !residual) = true → residual = false := by
  cases sketch <;> cases residual <;> decide

#print axioms weighted_coefficients
#print axioms central_coefficients
#print axioms weighted_no_common_sign
#print axioms central_no_common_sign
#print axioms transport_residual
#print axioms phase_residual
#print axioms screened_exact_admission
end ChemistryRayAdmission
