import Std
namespace TemporalCentralizer
def bx (a b : Bool) := Bool.xor a b
def parity : List Bool → Bool
  | [] => false
  | x :: xs => bx x (parity xs)
theorem product_pool (a : Bool) (bs : List Bool) :
    parity (bs.map (fun b => a && b)) = (a && parity bs) := by
  induction bs with
  | nil => cases a <;> rfl
  | cons b bs ih =>
    simp only [List.map_cons, parity, ih]
    cases a <;> cases b <;> cases parity bs <;> decide
theorem split_guard_bank (g p bank : Bool) :
    bx (bx bank (g && p)) ((!g) && p) = bx bank p := by
  cases g <;> cases p <;> cases bank <;> decide
theorem pivot_restore (bank p : Bool) (h : bank = p) :
    bx bank p = false := by
  subst bank
  cases p <;> decide
theorem pivot_phase (bank p h m : Bool) (he : bank = p) :
    (m && bank && h) = (m && p && h) := by rw [he]
theorem dirty_bank_echo (d p h : Bool) :
    bx (d && h) (bx d p && h) = (p && h) := by
  cases d <;> cases p <;> cases h <;> decide
#print axioms product_pool
#print axioms split_guard_bank
#print axioms pivot_restore
#print axioms pivot_phase
#print axioms dirty_bank_echo
end TemporalCentralizer
