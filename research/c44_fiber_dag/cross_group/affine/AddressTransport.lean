import Std

/-! A reversible address encoding can change group membership at zero Toffoli
cost. Conjugation pulls back the loader transition and every attached flag.
In the application flags are the HMR coefficients and the constant phase. -/
namespace C44.AddressTransport

def shear (d : Nat) (p : Nat → Bool) (x : Nat) : Nat :=
  if p x then x ^^^ d else x

theorem shear_involution (d : Nat) (p : Nat → Bool)
    (stable : ∀ x, p (x ^^^ d) = p x) (x : Nat) :
    shear d p (shear d p x) = x := by
  cases h : p x with
  | false => simp [shear,h]
  | true => simp [shear,h,stable,Nat.xor_assoc]

/-- Apply the same involution before and after one bank, touching only the
first (address) component. The witness contains words, phase and scratch. -/
def conjugate {A W : Type} (p : A → A) (k : A × W → A × W)
    (state : A × W) : A × W :=
  let out := k (p state.1,state.2)
  (p out.1,out.2)

theorem transport {A W : Type} (p : A → A) (h : ∀ a,p (p a) = a)
    (k : A × W → A × W) (input output : A → W)
    (step : ∀ a,k (a,input a) = (a,output a)) (a : A) :
    conjugate p k (a,input (p a)) = (a,output (p a)) := by
  simp [conjugate,step,h]

/-- The same involution pulls back the reverse transition independently. -/
theorem two_directions {A W : Type} (p : A → A) (h : ∀ a,p (p a) = a)
    (k : A × W → A × W) (entry exit : A → W)
    (forward : ∀ a,k (a,entry a) = (a,exit a))
    (backward : ∀ a,k (a,exit a) = (a,entry a)) (a : A) :
    conjugate p k (a,entry (p a)) = (a,exit (p a)) ∧
    conjugate p k (a,exit (p a)) = (a,entry (p a)) :=
    ⟨transport p h k entry exit forward a, transport p h k exit entry backward a⟩

/-- Concrete two-gate address relabeling selected by the cross-group screen. -/
def swapOnLowPair (x : BitVec 11) : BitVec 11 :=
  if (x &&& 2) = 0 then x ^^^ 1 else x

set_option maxRecDepth 20000
set_option maxHeartbeats 2400000

theorem concrete_involution : ∀ x : BitVec 11, swapOnLowPair (swapOnLowPair x) = x := by
  decide +kernel

theorem legal_domain : ∀ x : BitVec 11, (swapOnLowPair x < 1219) ↔ (x < 1219) := by
  decide +kernel

theorem head_domain : ∀ x : BitVec 11, (swapOnLowPair x < 76) ↔ (x < 76) := by
  decide +kernel

end C44.AddressTransport
#print axioms C44.AddressTransport.shear_involution
#print axioms C44.AddressTransport.two_directions
#print axioms C44.AddressTransport.concrete_involution
#print axioms C44.AddressTransport.legal_domain
#print axioms C44.AddressTransport.head_domain
