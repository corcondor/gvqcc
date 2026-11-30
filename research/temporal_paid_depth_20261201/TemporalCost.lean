import Std
namespace TemporalCost
def bx (a b : Bool) : Bool := Bool.xor a b
theorem dirty_two (x y p : Bool) :
    bx (bx x y) (bx x p) = bx y p := by
  cases x <;> cases y <;> cases p <;> decide
theorem fanin_two (x y t : Bool) :
    bx t (bx x y) = bx (bx t x) y := by
  cases x <;> cases y <;> cases t <;> decide
theorem paid_control_preserved (x y a b : Bool) :
    bx (bx x y) (bx x (a && b)) = bx y (a && b) :=
  dirty_two x y (a && b)
theorem conjugate_injection {V : Type} (add : V → V → V)
    (B Binv : V → V) (v r : V) (hB : B v = r)
    (hleft : ∀ x, Binv (B x) = x)
    (hadd : ∀ x y, B (add x y) = add (B x) (B y)) (x : V) :
    Binv (add (B x) r) = add x v := by
  calc
    Binv (add (B x) r) = Binv (B (add x v)) := by rw [hadd, hB]
    _ = add x v := hleft _
#print axioms dirty_two
#print axioms fanin_two
#print axioms paid_control_preserved
#print axioms conjugate_injection
end TemporalCost
