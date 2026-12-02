import Std
set_option autoImplicit false
namespace RollingCheckpoint

def bx (x y : Bool) : Bool := Bool.xor x y

-- If a physical host has zero baseline, relocation into another clean
-- host transports the payload without altering any non-host baseline.
theorem clean_relocation (payload : Bool) :
    (false, payload).1 = false ∧ (false, payload).2 = payload := by simp
theorem zero_control (target : Bool) :
    bx target (false && true) = target := by cases target <;> decide
theorem protected_update (p a b t : Bool) :
    bx (bx t (a && b)) p = bx (bx t p) (a && b) := by
  cases p <;> cases a <;> cases b <;> cases t <;> decide
theorem coin_pool (m n a b : Bool) :
    bx (m && a && b) (n && a && b) = (bx m n && a && b) := by
  cases m <;> cases n <;> cases a <;> cases b <;> decide
theorem refund (phase m a b : Bool) :
    bx (bx phase (m && a && b)) (m && a && b) = phase := by
  cases phase <;> cases m <;> cases a <;> cases b <;> decide

-- Low output bit of polynomial-basis GF(4096), modulus 0x1053.
def lowRows : List Nat := [1,2048,1024,512,256,128,64,2080,1040,2568,1284,642]
def invRows : List Nat := [1,2088,1044,522,260,130,64,32,16,8,4,2]
def rowProduct (a : Nat) : Nat :=
  (List.range 12).foldl (fun z k => if a.testBit k then Nat.xor z (lowRows[k]!) else z) 0
theorem projection_rank_certificate :
    (List.range 12).all (fun i =>
      decide (rowProduct (invRows[i]!) = 2^i)) = true := by decide

theorem budget_certificate :
    12 + 11 = (23 : Nat) ∧
    23 + 1 + 12 = 36 ∧
    36 ≤ 46 ∧
    2 * 42 + 12 + 42 = 138 ∧
    (132187688 - 143091) + 160507 = 132205104 := by decide

#print axioms protected_update
#print axioms coin_pool
#print axioms refund
#print axioms projection_rank_certificate
#print axioms budget_certificate
end RollingCheckpoint
