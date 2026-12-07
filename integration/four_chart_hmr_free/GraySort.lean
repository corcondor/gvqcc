import Init
namespace GraySort659
def bx (a b : Bool) : Bool := Bool.xor a b
def step (f a b : Bool) : Bool := bx (f && !(bx a b)) a
theorem step_law (f a b : Bool) :
    step f a b = (if a = b then bx f a else a) := by
  cases f <;> cases a <;> cases b <;> decide
def sign : List (Bool × Bool) → Bool
  | [] => false
  | (a,b)::xs => step (sign xs) a b
def distinct : List (Bool × Bool) → Bool
  | [] => false
  | (a,b)::xs => bx a b || distinct xs
def order : Bool → Bool → List (Bool × Bool) → Bool
  | _,_,[] => false
  | p,q,(a,b)::xs =>
    let u := bx p a
    let v := bx q b
    if u = v then order u v xs else u
theorem compare_correct (xs : List (Bool × Bool)) (p : Bool)
    (h : distinct xs = true) : order p p xs = bx p (sign xs) := by
  induction xs generalizing p with
  | nil => simp [distinct] at h
  | cons ab xs ih =>
    rcases ab with ⟨a,b⟩
    cases a <;> cases b <;> cases p <;>
      simp [distinct,order,sign,step,bx,Bool.xor] at h ⊢ <;>
      first | rfl | exact ih false h | exact ih true h | simpa [bx,Bool.xor] using ih false h | simpa [bx,Bool.xor] using ih true h
def sortedBit (a b f : Bool) : Bool × Bool :=
  let d := bx a b
  let u := bx a (f && d)
  (u, bx d u)
theorem conditional_exchange (a b f : Bool) :
    sortedBit a b f = (if f then (b,a) else (a,b)) := by
  cases a <;> cases b <;> cases f <;> decide
theorem tie_irrelevant (a f : Bool) : sortedBit a a f = (a,a) := by
  cases a <;> cases f <;> decide
theorem encode_decode (a b : Bool) : bx (bx a b) b = a := by
  cases a <;> cases b <;> decide
theorem linear_swap (a b c d f : Bool) :
    sortedBit (bx a c) (bx b d) f =
      (bx (sortedBit a b f).1 (sortedBit c d f).1,
       bx (sortedBit a b f).2 (sortedBit c d f).2) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases f <;> decide
theorem resource_accounting : (479694312 : Nat) - (3*12761485+9925597) = 431484260 ∧ 431484260 - 268435456 = 163048804 := by decide
#print axioms step_law
#print axioms compare_correct
#print axioms conditional_exchange
#print axioms tie_irrelevant
#print axioms encode_decode
#print axioms linear_swap
#print axioms resource_accounting
end GraySort659
