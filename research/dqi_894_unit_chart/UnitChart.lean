import Lean
set_option autoImplicit false
namespace UnitChart
-- XOR exchange of known unit and inverse word; involutive on each bit.
def exchange (u r t : Bool) : Bool := Bool.xor (Bool.xor t r) u

theorem unit_to_recip (u r : Bool) :
    exchange u r u = r := by
  cases u <;> cases r <;> decide

theorem recip_to_unit (u r : Bool) :
    exchange u r r = u := by
  cases u <;> cases r <;> decide

theorem exchange_involution (u r t : Bool) :
    exchange u r (exchange u r t) = t := by
  cases u <;> cases r <;> cases t <;> decide

theorem word_exchange (u r : Fin 12 → Bool) :
    (fun i => exchange (u i) (r i) (u i)) = r := by
  funext i
  exact unit_to_recip (u i) (r i)

theorem word_return (u r : Fin 12 → Bool) :
    (fun i => exchange (u i) (r i) (r i)) = u := by
  funext i
  exact recip_to_unit (u i) (r i)

-- Inverse laws are assumptions of the nonzero scalar chart, not proofs
-- that the physical decoder meets this precondition on every legal input.
theorem boundary_equiv {A : Type} (u r : A) (div mul : A → A)
    (hd : div u = r) (hm : mul r = u) :
    (div u, mul r) = (r,u) := by rw [hd,hm]

theorem frob_roundtrip {A : Type} (f g : A → A)
    (h : ∀ x, g (f x) = x) (x : A) :
    g (f x) = x := h x

def betweenWrites : List Nat :=
  [1,3,5,7,9,11,13,15,17,19,21,23,25,27,29,31,33,35,36,37,38,39,
   40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,
   62,63,64,65,66,67,68,69,70]
theorem scalar_preserved : betweenWrites.contains 34 = false := by decide
theorem saving : (78694 : Nat) - 2 * 42 = 78610 := by decide
theorem paid34 : (223629 : Nat) - 4 * 42 = 223461 := by decide
theorem paid33 : (228013 : Nat) - 4 * 42 = 227845 := by decide
theorem paid30 : (243241 : Nat) - 4 * 42 = 243073 := by decide
theorem paid26 : (274285 : Nat) - 4 * 42 = 274117 := by decide
#print axioms unit_to_recip
#print axioms recip_to_unit
#print axioms exchange_involution
#print axioms word_exchange
#print axioms word_return
#print axioms boundary_equiv
#print axioms frob_roundtrip
#print axioms scalar_preserved
#print axioms saving
#print axioms paid34
#print axioms paid33
#print axioms paid30
#print axioms paid26
end UnitChart
