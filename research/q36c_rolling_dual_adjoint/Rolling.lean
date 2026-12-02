import Std
set_option autoImplicit false
namespace RollingDualAdjoint
def x (a b : Bool) : Bool := Bool.xor a b
def parity : List Bool → Bool
  | [] => false
  | a :: as => x a (parity as)
theorem maskLinear (m a b : Bool) :
  Bool.and m (x a b) = x (Bool.and m a) (Bool.and m b) := by
  cases m <;> cases a <;> cases b <;> decide
theorem parityMask (m : Bool) (xs : List Bool) :
  Bool.and m (parity xs) = parity (xs.map (Bool.and m)) := by
  induction xs with
  | nil => cases m <;> decide
  | cons a as ih =>
    simp only [parity, List.map_cons, maskLinear, ih]
theorem xorAssoc (a b c : Bool) :
  x (x a b) c = x a (x b c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem rollingTransition (a b : Bool) : x a (x a b) = b := by
  cases a <;> cases b <;> decide
theorem rollingClosure (a : Bool) : x a a = false := by cases a <;> decide
theorem sharedCubic (a b d e : Bool) :
  x (Bool.and (Bool.and a b) d) (Bool.and (Bool.and a b) e) =
    Bool.and (Bool.and a b) (x d e) := by
  cases a <;> cases b <;> cases d <;> cases e <;> decide
theorem commutePhases (p a b : Bool) : x (x p a) b = x (x p b) a := by
  cases p <;> cases a <;> cases b <;> decide
theorem cleanBankRoundTrip (q a b : Bool) : x (x q (x a b)) (x a b) = q := by
  cases q <;> cases a <;> cases b <;> decide
theorem localCounts : (110455 + 114721 + 106511 : Nat) - (7758 + 7854 + 7686) = 308389 := by decide
theorem staticPaid : (311603 + 6983 : Nat) = 318586 := by decide
#print axioms maskLinear
#print axioms parityMask
#print axioms rollingTransition
#print axioms rollingClosure
#print axioms sharedCubic
#print axioms commutePhases
#print axioms cleanBankRoundTrip
#print axioms localCounts
#print axioms staticPaid
end RollingDualAdjoint
