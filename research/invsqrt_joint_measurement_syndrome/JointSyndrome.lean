import Std
set_option maxHeartbeats 0
namespace JointSyndrome
local infixl:65 " ^^^ " => Bool.xor

-- Extracted factor form of the physical correction interval [24025,24207).
-- The letters A,B,D,E,F,G,H stand for the actual Boolean factors.
def table (a b c A B D E F G H : Bool) : Bool :=
  if c then
    (((if b then B else A) ^^^ D) ^^^ ((E ^^^ a) && F)) ^^^
      ((E ^^^ a) && G && H)
  else
    ((if b then A ^^^ B else false) ^^^
      (a && (F ^^^ (G && H))))

def factored (a b c A B D E F G H : Bool) : Bool :=
  ((b && (A ^^^ B)) ^^^ (c && (A ^^^ D))) ^^^
    ((a ^^^ (c && E)) && (F ^^^ (G && H)))

theorem phase_factorization (a b c A B D E F G H : Bool) :
    table a b c A B D E F G H =
      factored a b c A B D E F G H := by
  cases a <;> cases b <;> cases c <;> cases A <;> cases B <;>
    cases D <;> cases E <;> cases F <;> cases G <;> cases H <;> rfl

-- Exact inverse-transpose transformation for CX(q30,q34) before two HMRs.
theorem dual_coin_transport (f g m n : Bool) :
    (((m ^^^ n) && f) ^^^ (n && (f ^^^ g))) =
      ((m && f) ^^^ (n && g)) := by
  cases f <;> cases g <;> cases m <;> cases n <;> rfl

theorem decode_inverse (m n : Bool) : (m ^^^ n) ^^^ n = m := by
  cases m <;> cases n <;> rfl

-- Reversible relabeling of two uniform coins preserves any cost mean.
theorem cost_sum_invariant (C : Bool → Bool → Nat) :
    C false false + C true true + C true false + C false true =
      C false false + C false true + C true false + C true true := by
  omega

-- A diagonal pre-measurement phase gauge is legal only with repayment.
theorem phase_gauge (p h : Bool) : h ^^^ (p ^^^ h) = p := by
  cases p <;> cases h <;> rfl

def paid (a b c : Bool) : Nat :=
  if c then 6 else if a then (if b then 4 else 3) else (if b then 2 else 0)

theorem exact_cost_sum :
    paid false false false + paid false false true +
    paid false true false + paid false true true +
    paid true false false + paid true false true +
    paid true true false + paid true true true = 33 := by decide

-- Fixed c=0 correction cost (not a permission to force HMR outcomes).
theorem c_zero_cost_sum :
    paid false false false + paid false true false +
    paid true false false + paid true true false = 9 := by decide

#print axioms phase_factorization
#print axioms dual_coin_transport
#print axioms decode_inverse
#print axioms cost_sum_invariant
#print axioms phase_gauge
#print axioms exact_cost_sum
#print axioms c_zero_cost_sum
end JointSyndrome
