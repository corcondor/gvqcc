import Std

namespace TemporalToeplitz

abbrev Row := List Nat
abbrev State := Nat → Bool
abbrev Matrix := Nat → Row

def evalRow : Row → State → Bool
  | [], _ => false
  | i :: r, x => x i ^^ evalRow r x

theorem xor_assoc' (a b c : Bool) :
    ((a ^^ b) ^^ c) = (a ^^ (b ^^ c)) := by
  cases a <;> cases b <;> cases c <;> decide

theorem xor_interchange (a b c d : Bool) :
    ((a ^^ b) ^^ (c ^^ d)) = ((a ^^ c) ^^ (b ^^ d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem xor_four (a b c d : Bool) :
    (a ^^ ((b ^^ c) ^^ d)) = ((a ^^ b) ^^ (c ^^ d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem xor_false' (a : Bool) : (a ^^ false) = a := by
  cases a <;> decide

theorem false_xor' (a : Bool) : (false ^^ a) = a := by
  cases a <;> decide

theorem xor_cancel_left (a b : Bool) : (a ^^ (a ^^ b)) = b := by
  cases a <;> cases b <;> decide

theorem xor_self' (a : Bool) : (a ^^ a) = false := by
  cases a <;> decide

theorem evalRow_append (a b : Row) (x : State) :
    evalRow (a ++ b) x = (evalRow a x ^^ evalRow b x) := by
  induction a with
  | nil => simp [evalRow]
  | cons i a ih =>
    simp only [List.cons_append, evalRow, ih]
    exact (xor_assoc' (x i) (evalRow a x) (evalRow b x)).symm

theorem evalRow_xor (a : Row) (x y : State) :
    evalRow a (fun i => x i ^^ y i) = (evalRow a x ^^ evalRow a y) := by
  induction a with
  | nil => rfl
  | cons i a ih =>
    simp only [evalRow, ih]
    exact xor_interchange (x i) (y i) (evalRow a x) (evalRow a y)

def pull (a : Matrix) : Row → Row
  | [] => []
  | i :: r => a i ++ pull a r

theorem pull_eval (a : Matrix) (m : Row) (x : State) :
    evalRow (pull a m) x = evalRow m (fun i => evalRow (a i) x) := by
  induction m with
  | nil => rfl
  | cons i m ih =>
    simp only [pull, evalRow_append, evalRow, ih]

structure Step where
  rows : Matrix
  bias : State
  debt : Row

def advance (s : Step) (x : State) : State :=
  fun i => evalRow (s.rows i) x ^^ s.bias i

theorem affine_pull (s : Step) (m : Row) (x : State) :
    evalRow m (advance s x) =
      (evalRow (pull s.rows m) x ^^ evalRow m s.bias) := by
  unfold advance
  rw [evalRow_xor, pull_eval]

def runState : List Step → State → State
  | [], x => x
  | s :: ss, x => runState ss (advance s x)

def trajectoryDebt : List Step → State → Bool
  | [], _ => false
  | s :: ss, x => evalRow s.debt x ^^ trajectoryDebt ss (advance s x)

def forward : List Step → State → Row → Bool
  | [], x, m => evalRow m x
  | s :: ss, x, m => evalRow s.debt x ^^ forward ss (advance s x) m

def back : List Step → Row → Row × Bool
  | [], m => (m, false)
  | s :: ss, m =>
    let b := back ss m
    (s.debt ++ pull s.rows b.1, evalRow b.1 s.bias ^^ b.2)

theorem forward_split (ss : List Step) (x : State) (m : Row) :
    forward ss x m = (trajectoryDebt ss x ^^ evalRow m (runState ss x)) := by
  induction ss generalizing x with
  | nil => simp [forward, trajectoryDebt, runState]
  | cons s ss ih =>
    simp only [forward, trajectoryDebt, runState, ih]
    exact (xor_assoc' (evalRow s.debt x)
      (trajectoryDebt ss (advance s x)) (evalRow m (runState ss (advance s x)))).symm

theorem forward_back (ss : List Step) (x : State) (m : Row) :
    forward ss x m = (evalRow (back ss m).1 x ^^ (back ss m).2) := by
  induction ss generalizing x with
  | nil => simp [forward, back]
  | cons s ss ih =>
    simp only [forward, back]
    rw [ih (advance s x), affine_pull, evalRow_append]
    exact xor_four (evalRow s.debt x)
      (evalRow (pull s.rows (back ss m).1) x)
      (evalRow (back ss m).1 s.bias) (back ss m).2

/-- Toeplitz seed diagonals, indexed without signed integers. -/
def toeplitz (seed : State) (width : Nat) : Matrix :=
  fun i => (List.range width).filter (fun j => seed (i + (width - 1 - j)))

def terminalMask (seed : State) (width : Nat) (exact measured : Row) : Row :=
  exact ++ pull (toeplitz seed width) measured

/-- Exact ghost masks and sampled sketch masks share one backward recurrence.
    This is pointwise for every fixed seed and HMR record, not a statement
    that a sketched zero test is equal to an exact zero test. -/
theorem joint_transport (ss : List Step) (x seed : State) (width : Nat)
    (exact measured : Row) :
    ((trajectoryDebt ss x ^^ evalRow exact (runState ss x)) ^^
      evalRow measured (fun i => evalRow (toeplitz seed width i) (runState ss x))) =
      (evalRow (back ss (terminalMask seed width exact measured)).1 x ^^
       (back ss (terminalMask seed width exact measured)).2) := by
  calc
    _ = (trajectoryDebt ss x ^^ evalRow (terminalMask seed width exact measured)
        (runState ss x)) := by
      rw [terminalMask, evalRow_append, pull_eval, xor_assoc']
    _ = forward ss x (terminalMask seed width exact measured) :=
      (forward_split ss x (terminalMask seed width exact measured)).symm
    _ = _ := forward_back ss x (terminalMask seed width exact measured)

/-- Applying the pulled-back correction cancels the original phase bit. -/
theorem joint_cancels (ss : List Step) (x seed : State) (width : Nat)
    (exact measured : Row) :
    (((trajectoryDebt ss x ^^ evalRow exact (runState ss x)) ^^
      evalRow measured (fun i => evalRow (toeplitz seed width i) (runState ss x))) ^^
      (evalRow (back ss (terminalMask seed width exact measured)).1 x ^^
       (back ss (terminalMask seed width exact measured)).2)) = false := by
  rw [joint_transport]
  exact xor_self' _

theorem evalRow_congr (r : Row) (x y : State)
    (h : ∀ i, i ∈ r → x i = y i) : evalRow r x = evalRow r y := by
  induction r with
  | nil => rfl
  | cons i r ih =>
    have hi := h i (by simp)
    have hr : ∀ j, j ∈ r → x j = y j := by
      intro j hj
      exact h j (by simp [hj])
    simp only [evalRow, hi, ih hr]

/-- Reversing the input column order makes the Toeplitz diagonal index i+j. -/
def diagonalDot (i : Nat) (support : Row) (seed : State) : Bool :=
  evalRow support (fun j => seed (i+j))

theorem pivot_decomposition (i p : Nat) (lower : Row) (seed : State) :
    diagonalDot i (p :: lower) seed = (seed (i+p) ^^ diagonalDot i lower seed) := rfl

theorem lower_dependency (i p : Nat) (lower : Row) (x y : State)
    (h : ∀ j, j ∈ lower → j < p)
    (agree : ∀ k, k < i+p → x k = y k) :
    diagonalDot i lower x = diagonalDot i lower y := by
  unfold diagonalDot
  apply evalRow_congr
  intro j hj
  apply agree
  have hj' := h j hj
  omega

/-- Arbitrary triangular seed equations: new bit XOR a function of the
    earlier bits. Nonzero residual with a maximal support pivot has this form. -/
def decode (f : List Bool → Bool) (pre : List Bool) : List Bool → List Bool
  | [] => []
  | b :: bs => (f pre ^^ b) :: decode f (pre ++ [b]) bs

def encode (f : List Bool → Bool) (pre : List Bool) : List Bool → List Bool
  | [] => []
  | y :: ys =>
    let b := f pre ^^ y
    b :: encode f (pre ++ [b]) ys

theorem decode_encode (f : List Bool → Bool) (p ys : List Bool) :
    decode f p (encode f p ys) = ys := by
  induction ys generalizing p with
  | nil => rfl
  | cons y ys ih => simp only [encode, decode, xor_cancel_left, ih]

theorem encode_decode (f : List Bool → Bool) (p bs : List Bool) :
    encode f p (decode f p bs) = bs := by
  induction bs generalizing p with
  | nil => rfl
  | cons b bs ih => simp only [decode, encode, xor_cancel_left, ih]

theorem unique_seed (f : List Bool → Bool) (p target b : List Bool) :
    decode f p b = target ↔ b = encode f p target := by
  constructor
  · intro h
    calc
      b = encode f p (decode f p b) := (encode_decode f p b).symm
      _ = encode f p target := congrArg (encode f p) h
  · intro h
    rw [h, decode_encode]

theorem seed_length (f : List Bool → Bool) (p ys : List Bool) :
    (encode f p ys).length = ys.length := by
  induction ys generalizing p with
  | nil => rfl
  | cons y ys ih => simp [encode, ih]

/-- Same measured-mask correction can share a live common quadratic factor. -/
def pool : List Bool → Bool
  | [] => false
  | x :: xs => x ^^ pool xs

theorem pool_factor (a b : Bool) (xs : List Bool) :
    pool (xs.map (fun z => (a && b) && z)) = ((a && b) && pool xs) := by
  induction xs with
  | nil => cases a <;> cases b <;> rfl
  | cons z xs ih =>
    simp only [List.map_cons, pool, ih]
    generalize hp : pool xs = p
    cases a <;> cases b <;> cases z <;> cases p <;> rfl

#print axioms pull_eval
#print axioms affine_pull
#print axioms forward_back
#print axioms joint_transport
#print axioms joint_cancels
#print axioms pivot_decomposition
#print axioms lower_dependency
#print axioms decode_encode
#print axioms encode_decode
#print axioms unique_seed
#print axioms seed_length
#print axioms pool_factor

end TemporalToeplitz

-- Two-sided product retention and systematic sketch. Reuse #410 transport
-- and triangular seed lemmas verbatim; these are local algebraic laws.
namespace TwoSidedTemporal
open TemporalToeplitz

theorem first_copy_erase (a b : Bool) :
    ((a && b) ^^ (a && b)) = false := by
  cases a <;> cases b <;> decide

theorem systematic_involution (head projectedTail : Bool) :
    ((head ^^ projectedTail) ^^ projectedTail) = head := by
  cases head <;> cases projectedTail <;> decide

theorem recover_pivot (p acc : Bool) (h : (p ^^ acc) = false) :
    p = acc := by
  cases p <;> cases acc <;> simp_all

theorem relation_append (a b : Row) (x : State)
    (ha : evalRow a x = false) (hb : evalRow b x = false) :
    evalRow (a ++ b) x = false := by
  simp only [evalRow_append, ha, hb, Bool.xor_self]

theorem adaptive_relation (r s : Row) (x : State) (choose : Bool)
    (hr : evalRow r x = false) (hs : evalRow s x = false) :
    evalRow (if choose then r else s) x = false := by
  cases choose <;> simp_all

theorem systematic_zero_seed_unique (f : List Bool → Bool)
    (pre head seed : List Bool) :
    decode f pre seed = head ↔ seed = encode f pre head :=
  unique_seed f pre head seed

theorem product_budget (inactiveOld inactiveNew : Nat)
    (h : inactiveNew ≤ inactiveOld) :
    inactiveNew + 333634 ≤ inactiveOld + 333634 := by omega

#print axioms first_copy_erase
#print axioms systematic_involution
#print axioms recover_pivot
#print axioms relation_append
#print axioms adaptive_relation
#print axioms systematic_zero_seed_unique
#print axioms product_budget
end TwoSidedTemporal
