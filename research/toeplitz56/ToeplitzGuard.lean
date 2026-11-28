import Std

namespace ToeplitzGuard

theorem xor_cancel (a b : Bool) : ((a ^^ b) ^^ b) = a := by
  cases a <;> cases b <;> decide

/-- A causal row equation, after conditioning on nonpivot seed bits. -/
def encode (f : List Bool → Bool) (past : List Bool) : List Bool → List Bool
  | [] => []
  | x :: xs => (x ^^ f past) :: encode f (x :: past) xs

def decode (f : List Bool → Bool) (past : List Bool) : List Bool → List Bool
  | [] => []
  | y :: ys =>
    let x := y ^^ f past
    x :: decode f (x :: past) ys

theorem decode_encode (f : List Bool → Bool) (past xs : List Bool) :
    decode f past (encode f past xs) = xs := by
  induction xs generalizing past with
  | nil => rfl
  | cons x xs ih =>
    change ((x ^^ f past) ^^ f past) :: decode f (((x ^^ f past) ^^ f past) :: past) (encode f (x :: past) xs) = x :: xs
    rw [xor_cancel, ih]

theorem encode_decode (f : List Bool → Bool) (past ys : List Bool) :
    encode f past (decode f past ys) = ys := by
  induction ys generalizing past with
  | nil => rfl
  | cons y ys ih =>
    change ((y ^^ f past) ^^ f past) :: encode f ((y ^^ f past) :: past) (decode f ((y ^^ f past) :: past) ys) = y :: ys
    rw [xor_cancel, ih]

theorem encode_length (f : List Bool → Bool) (past xs : List Bool) :
    (encode f past xs).length = xs.length := by
  induction xs generalizing past with
  | nil => rfl
  | cons x xs ih => simp [encode, ih]

theorem pivot_index (i n j0 j : Nat) (h : j0 < j) (hj : j < n) :
    i+n-1-j < i+n-1-j0 := by omega

theorem pivot_distinct (i i' n j0 : Nat) (h : i < i') (hj : j0 < n) :
    i+n-1-j0 < i'+n-1-j0 := by omega

theorem static_saving : 778 - (56 - 2) = (724 : Nat) := by decide

theorem seed_count : 56 + 784 - 1 = (839 : Nat) := by decide

#print axioms xor_cancel
#print axioms decode_encode
#print axioms encode_decode
#print axioms encode_length
#print axioms pivot_index
#print axioms pivot_distinct
#print axioms static_saving
#print axioms seed_count

end ToeplitzGuard
