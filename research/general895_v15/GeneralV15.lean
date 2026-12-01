import Std
set_option autoImplicit false
namespace GeneralV15

def mulStep (a : Nat) : Nat := if a.testBit 3 then Nat.xor (2*a) 19 else 2*a
def mulN (a b : Nat) : Nat → Nat
  | 0 => 0
  | k+1 => Nat.xor (if b % 2 = 1 then a else 0) (mulN (mulStep a) (b/2) k)
def bx (a b : Bool) : Bool := Bool.xor a b
def bit (b : Bool) : Nat := if b then 1 else 0
def inv5 (x : Nat) : Nat :=
  let a := x.testBit 0
  let b := x.testBit 1
  let c := x.testBit 2
  let d := x.testBit 3
  let g1 := !a && !b
  let g2 := bx (bx a b) c && bx (!d) g1
  let g3 := bx (bx (!a) c) d && bx (bx b c) g1
  let g4 := bx (!c) d && bx (!c) g3
  let g5 := bx (bx (bx b c) g2) g3 && bx (bx (!a) d) g4
  bit (bx (bx (bx (!a) b) c) g5) +
  2 * bit (bx (bx (bx (bx a c) g1) g2) g3) +
  4 * bit (bx (bx (bx (bx (!b) c) d) g1) g4) +
  8 * bit (bx (bx (bx (!a) c) g2) g5)

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem gf16_table : ∀ x : Fin 16,
    (if x.val = 0 then inv5 x.val = 0 else mulN x.val (inv5 x.val) 4 = 1) := by decide

theorem dirty_echo (a b d t : Bool) :
    let d1 := bx d a
    let t1 := bx t (d1 && b)
    let d2 := bx d1 a
    let t2 := bx t1 (d2 && b)
    (d2,t2) = (d,bx t (a && b)) := by
  cases a <;> cases b <;> cases d <;> cases t <;> decide

theorem pivot_add (p d a b : Bool) :
    let d1 := bx d p
    let p1 := bx p (a && b)
    (p1,bx d1 p1) = (bx p (a && b),bx d (a && b)) := by
  cases p <;> cases d <;> cases a <;> cases b <;> decide

theorem pivot_fanout (p d e h : Bool) :
    (bx (bx d p) (bx p h), bx (bx e p) (bx p h)) =
      (bx d h,bx e h) := by
  cases p <;> cases d <;> cases e <;> cases h <;> decide

theorem phase_repay (m a b : Bool) :
    bx (m && (a && b)) ((m && a) && b) = false := by
  cases m <;> cases a <;> cases b <;> decide

theorem mask_guard (on lt : Bool) :
    bx on (on && lt) = (on && !lt) := by
  cases on <;> cases lt <;> decide

theorem priority_split (p a b : Bool) :
    ((p && !a) || (p && a && !b)) = (p && !(a && b)) := by
  cases p <;> cases a <;> cases b <;> decide

theorem priority_disjoint (p a b : Bool) :
    ((p && !a) && (p && a && !b)) = false := by
  cases p <;> cases a <;> cases b <;> decide

def zeroPrefix (xs : List Bool) : Bool :=
  match xs with
  | [] => true
  | x :: rest => x && zeroPrefix rest

def flags (p : Bool) (xs : List Bool) : List Bool :=
  match xs with
  | [] => []
  | x :: rest => (p && !x) :: flags (p && x) rest

theorem prefix_append (xs ys : List Bool) :
    zeroPrefix (xs ++ ys) = (zeroPrefix xs && zeroPrefix ys) := by
  induction xs with
  | nil => simp [zeroPrefix]
  | cons a rest ih =>
    simp only [List.cons_append,zeroPrefix,ih]
    cases a <;> rfl

theorem flags_append (p : Bool) (xs ys : List Bool) :
    flags p (xs ++ ys) =
      flags p xs ++ flags (p && zeroPrefix xs) ys := by
  induction xs generalizing p with
  | nil => simp [flags,zeroPrefix]
  | cons a rest ih =>
    simp only [List.cons_append,flags,zeroPrefix,ih]
    rw [Bool.and_assoc]

theorem paid_delta : (3057811 : Nat) = 3009199 + 48612 := by decide
theorem hmr_delta : (2581695 : Nat) = 2445023 + 136672 := by decide
theorem operation_delta : (168333733 : Nat) = 166919275 + 1414458 := by decide
#print axioms gf16_table
#print axioms dirty_echo
#print axioms pivot_add
#print axioms pivot_fanout
#print axioms phase_repay
#print axioms mask_guard
#print axioms priority_split
#print axioms priority_disjoint
#print axioms prefix_append
#print axioms flags_append
#print axioms paid_delta
#print axioms hmr_delta
#print axioms operation_delta
end GeneralV15
