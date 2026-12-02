import Std
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace All27
def direct (j k : Nat) := k * (8+j) + k*(k-1)/2
def build (k : Nat) := k*k+2*k-5
def applyCost (j k : Nat) := 4*(6+j+k)-2
def admissible (j k : Nat) : Bool := decide (3 ≤ k ∧ j+k ≤ 27)
def bound (j k : Nat) : Bool :=
  if admissible j k then decide (25*direct j k ≤ 38*build k+25*applyCost j k) else true
theorem complete_finite_cut_certificate :
    (List.range 27).all (fun j => (List.range 28).all (fun k => bound j k)) = true := by decide
theorem critical_cut :
    25*direct 19 8 = 38*build 8+25*applyCost 19 8 := by decide
theorem total_original : direct 0 27 * 42 = 23814 := by decide
theorem terminal_eight : (direct 19 8 = 244) ∧ (build 8 = 75) ∧ (applyCost 19 8 = 130) := by decide
#print axioms complete_finite_cut_certificate
#print axioms critical_cut
#print axioms total_original
#print axioms terminal_eight
end All27
