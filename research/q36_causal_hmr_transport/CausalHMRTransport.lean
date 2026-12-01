import Std
set_option warningAsError true
namespace CausalHMRTransport

def x (a b : Bool) : Bool := a != b

-- A transported reset is valid only if the retained bit is cleared.
theorem skip_zero (q m : Bool) (h : q = false) :
    (q, m && q) = (false,false) := by
  subst q
  cases m <;> decide

theorem coherent_reset (q f : Bool) (h : q = f) : x q f = false := by
  subst q
  cases f <;> decide

-- Affine defect transport through CX.
theorem cx_transport (a b d e f : Bool) :
    x (x b (d && f)) (x a (e && f)) =
      x (x b a) ((x d e) && f) := by
  cases a <;> cases b <;> cases d <;> cases e <;> cases f <;> decide

-- A control-invariant nonlinear gate transports a target displacement unchanged.
theorem ccx_transport (a b q d f : Bool) :
    x (x q (d && f)) (a && b) =
      x (x q (a && b)) (d && f) := by
  cases a <;> cases b <;> cases q <;> cases d <;> cases f <;> decide

-- A quotient coordinate is independent of the displacement coefficient.
theorem quotient_invariant (a p d f : Bool) :
    x (x a (d && f)) (d && x p f) = x a (d && p) := by
  cases a <;> cases p <;> cases d <;> cases f <;> decide

theorem phase_invariant (a b f : Bool) :
    (a && b) = (x a (false && f) && b) := by
  cases a <;> cases b <;> cases f <;> decide

-- Cost gain on selected histories, with twice-cost units for a fair HMR.
theorem restricted_cost (c0 c1 k : Nat) (h : c0 + 2*k < c1) :
    2*(c0+k) < c0+c1 := by omega

-- A rare nonzero retained value is already a failure of deterministic reset.
theorem nonzero_counterexample (q : Bool) (h : q = true) :
    q != false := by subst q; decide

#print axioms skip_zero
#print axioms coherent_reset
#print axioms cx_transport
#print axioms ccx_transport
#print axioms quotient_invariant
#print axioms phase_invariant
#print axioms restricted_cost
#print axioms nonzero_counterexample
end CausalHMRTransport
