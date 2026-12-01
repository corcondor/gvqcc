/-! Local field and resource identities for the norm-retention macro.
Native KMB testing is separate; this is not a whole-decoder proof. -/
set_option maxRecDepth 65536
set_option maxHeartbeats 0
namespace NormRetain
def mulStep (a : Nat) : Nat := if a.testBit 5 then (2*a) ^^^ 67 else 2*a
def mulLoop : Nat → Nat → Nat → Nat → Nat
  | 0, _, _, z => z
  | n+1, a, b, z => mulLoop n (mulStep a) (b/2) (if b.testBit 0 then z ^^^ a else z)
def mul (a b : Nat) := mulLoop 6 a b 0
def sq (a : Nat) := mul a a
def inv0 (a : Nat) : Nat :=
  let a2 := sq a
  let a4 := sq a2
  let a8 := sq a4
  let a16 := sq a8
  let a32 := sq a16
  mul (mul (mul (mul a2 a4) a8) a16) a32
def norm (a b : Nat) := sq a ^^^ mul a b ^^^ mul 42 (sq b)
theorem inverse_zero : inv0 0 = 0 := by decide
theorem inverse_nonzero :
    (List.range 64).all (fun c => mul c (inv0 c) == (if c == 0 then 0 else 1)) = true := by decide
theorem norm_zero_exact :
    (List.range 64).all (fun a =>
      (List.range 64).all (fun b => (norm a b == 0) == (a == 0 && b == 0))) = true := by decide
theorem division_contract :
    (List.range 64).all (fun c =>
      (List.range 64).all (fun v =>
        mul (mul c v) (inv0 c) == (if c == 0 then 0 else v))) = true := by decide
theorem phase_repay (p m v : Bool) :
    ((p != (m && v)) != (m && v)) = p := by cases p <;> cases m <;> cases v <;> decide
theorem paid_counts : (15+21+4*15+15+4 : Nat) = 115 ∧
    (15+19+4*15+4 : Nat) = 98 := by decide
theorem uniform_mask_saving : (115*64-4 : Nat) - (98*64-4) = 17*64 := by decide
theorem cap_safe (live cap : Nat) (h : live+18 ≤ cap) : live+12 ≤ cap := by omega
#print axioms inverse_zero
#print axioms inverse_nonzero
#print axioms norm_zero_exact
#print axioms division_contract
#print axioms phase_repay
#print axioms paid_counts
#print axioms uniform_mask_saving
#print axioms cap_safe
end NormRetain
