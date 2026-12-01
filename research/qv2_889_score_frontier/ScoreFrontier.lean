import Std
set_option warningAsError true
namespace ScoreFrontier
def bx (a b : Bool) : Bool := Bool.xor a b
def p (k : Fin 7) : Nat :=
  match k.val with
  | 0 => 103
  | 1 => 102
  | 2 => 100
  | 3 => 97
  | 4 => 96
  | 5 => 95
  | _ => 94
theorem monotone_retention : ∀ a b : Fin 7, a ≤ b → p b ≤ p a := by decide
theorem fixed_width_optimal (a b : Fin 7) (h : a ≤ b) (q : Nat) :
    q*q*p b ≤ q*q*p a :=
  Nat.mul_le_mul_left (q*q) (monotone_retention a b h)
theorem strict_cost_order (q q' t t' r : Nat) (hr : 0 < r)
    (h : q*q*t < q'*q'*t') : r*(q*q*t) < r*(q'*q'*t') :=
  Nat.mul_lt_mul_of_pos_left h hr
theorem phase_repayment (a b m z : Bool) :
    bx (bx z (m && a && b)) (m && a && b) = z := by
  cases a <;> cases b <;> cases m <;> cases z <;> decide
theorem one_extra_wire_748_insufficient :
    (890:Nat)^2 * (333238 - 748) > 889^2 * 333238 := by decide
theorem one_extra_wire_749_sufficient :
    (890:Nat)^2 * (333238 - 749) < 889^2 * 333238 := by decide
theorem three_extra_wire_2237_insufficient :
    (892:Nat)^2 * (333238 - 2237) > 889^2 * 333238 := by decide
theorem six_extra_wire_4454_sufficient :
    (895:Nat)^2 * (333238 - 4454) < 889^2 * 333238 := by decide
#print axioms monotone_retention
#print axioms fixed_width_optimal
#print axioms strict_cost_order
#print axioms phase_repayment
#print axioms one_extra_wire_748_insufficient
#print axioms one_extra_wire_749_sufficient
#print axioms three_extra_wire_2237_insufficient
#print axioms six_extra_wire_4454_sufficient
end ScoreFrontier
