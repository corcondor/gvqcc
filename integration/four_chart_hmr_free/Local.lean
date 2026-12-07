import Init
namespace FourChartIntegration
def bx (a b : Bool) : Bool := Bool.xor a b
-- Phase debt is repaired with the same measurement outcome; no new draw.
theorem hmr_debt (s x p r : Bool) :
    bx (bx s (bx x p && r)) (p && r) = bx s (x && r) := by
  cases s <;> cases x <;> cases p <;> cases r <;> decide
-- Fanout conjugation performs the same data update while retaining the product.
theorem fanout (x y p : Bool) :
    bx (bx y x) (bx x p) = bx y p := by
  cases x <;> cases y <;> cases p <;> decide
-- Actual endpoint for the HMR-free alternative: original t and scratch zero,
-- transported difference p on scratch and the dirty coordinate x.
-- CX scratch t; CX t x; CX t scratch.
theorem endpoint (p x : Bool) :
    let t := bx false p
    let y := bx (bx x p) t
    let z := bx p t
    (t,y,z) = (p,x,false) := by
  cases p <;> cases x <;> decide
theorem alias_xor (old new mask : Bool) (h : old = new) :
    bx old mask = bx new mask := by rw [h]
theorem paid (n : Nat) :
    (318485 : Nat) - 4 = 318481 ∧ (n+4)-4 = n := by
  constructor
  · decide
  · omega
theorem instruction_count :
    (479712763 : Nat) - 479694311 = 18452 := by decide
theorem depth_bucket :
    (2:Nat)^28 < 479694311 ∧ 479694311 ≤ 2^29 := by decide
#print axioms hmr_debt
#print axioms fanout
#print axioms endpoint
#print axioms alias_xor
#print axioms paid
#print axioms instruction_count
#print axioms depth_bucket
end FourChartIntegration
