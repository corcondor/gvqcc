import Std
set_option autoImplicit false
namespace ProjectiveMomentForest
def x (a b : Bool) : Bool := Bool.xor a b
def parity : List Bool → Bool
 | [] => false
 | a::as => x a (parity as)
theorem parity_add (a b : Bool) : x a b = x b a := by
  cases a <;> cases b <;> decide
-- Reconstructing the missing pair product from the entire five-pair bundle
-- is exact under the four surviving pair controls.
theorem parity_proxy (p a b c d : Bool) :
    (p && a && b && c && d) =
      (x (x (x (x p a) b) c) d && a && b && c && d) := by
  cases p <;> cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem loan_restore (h v : Bool) : x (x h v) v = h := by
  cases h <;> cases v <;> decide
theorem coherent_clear (h v : Bool) (e : h = v) : x h v = false := by
  rw [e];cases v <;> decide
theorem classical_pair (q a b : Bool) :
    (x q a && x q b) = x (q && !(x a b)) (a && b) := by
  cases q <;> cases a <;> cases b <;> decide
theorem alternative_closure (p q : Bool) (hp : p = false) (hq : q = false) :
    x p q = false := by rw [hp,hq];decide
theorem amortization (saving loan : Nat) (h : loan < saving) :
    saving - loan ≥ 1 := by omega
theorem starter_retirement : (10 : Nat) - 9 = 1 := by decide
theorem pivot_paid : (11 : Nat) - 10 = 1 := by decide
#print axioms parity_proxy
#print axioms loan_restore
#print axioms coherent_clear
#print axioms classical_pair
#print axioms alternative_closure
#print axioms amortization
#print axioms starter_retirement
#print axioms pivot_paid
end ProjectiveMomentForest
