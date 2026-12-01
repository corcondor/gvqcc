import Lean
set_option autoImplicit false
set_option maxRecDepth 65536
set_option maxHeartbeats 0
namespace GeneralFlagErase
theorem xor_phase (m a b : Bool) : (m && Bool.xor a b) = Bool.xor (m && a) (m && b) := by
  cases m <;> cases a <;> cases b <;> decide
theorem repay (m f p : Bool) : Bool.xor (Bool.xor p (m && f)) (m && f) = p := by
  cases m <;> cases f <;> cases p <;> decide
theorem complement_repay (m on f p : Bool) :
    Bool.xor (Bool.xor (Bool.xor p (m && Bool.xor on f)) (m && on)) (m && f) = p := by
  cases m <;> cases on <;> cases f <;> cases p <;> decide
def xsum : List Bool → Bool
  | [] => false
  | a :: xs => Bool.xor a (xsum xs)
theorem phase_distribute (m : Bool) (xs : List Bool) :
    (m && xsum xs) = xsum (xs.map (fun a => m && a)) := by
  induction xs with
  | nil => cases m <;> decide
  | cons a xs ih =>
    change (m && Bool.xor a (xsum xs)) = Bool.xor (m && a) (xsum (xs.map (fun a => m && a)))
    rw [xor_phase, ih]
def term (lim v b : Nat) : Bool := lim.testBit b &&
  (List.range 6).all (fun j => if j < b then true else if j = b then !(v.testBit j) else v.testBit j == lim.testBit j)
def pred (lim v : Nat) : Bool := xsum ((List.range 6).map (term lim v))
theorem exact_less : (List.range 64).all (fun lim =>
    (List.range 64).all (fun v => pred lim v == decide (v < lim))) = true := by decide
theorem paid_delta : 3136021 - 3057811 = (78210 : Nat) := by decide
#print axioms xor_phase
#print axioms repay
#print axioms complement_repay
#print axioms phase_distribute
#print axioms exact_less
#print axioms paid_delta
end GeneralFlagErase
