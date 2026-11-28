import Std
namespace FrameMux
def sel (a b c d : Bool) (x y z w : Bool) : Bool :=
  if a then x else if b then y else if c then z else if d then w else false
def exclusive (a b c d : Bool) : Bool :=
  !((a && b) || (a && c) || (a && d) || (b && c) || (b && d) || (c && d))
def old (a b c d x y z w : Bool) : Bool :=
  Bool.xor (Bool.xor (a && x) (b && y)) (Bool.xor (c && z) (d && w))
theorem exclusive_mux (a b c d x y z w : Bool)
    (h : exclusive a b c d = true) :
    old a b c d x y z w = sel a b c d x y z w := by
  cases a <;> cases b <;> cases c <;> cases d <;>
    simp_all [exclusive, old, sel]
def count4 (a b c d : Bool) : Nat :=
  (if a then 1 else 0) + (if b then 1 else 0) +
  (if c then 1 else 0) + (if d then 1 else 0)
theorem executed_same (a b c d : Bool)
    (h : exclusive a b c d = true) :
    count4 a b c d = (if a || b || c || d then 1 else 0) := by
  cases a <;> cases b <;> cases c <;> cases d <;>
    simp_all [exclusive, count4]
def maskA (a b c : Bool) : Nat :=
  match a,b,c with
  | false,false,false => 48
  | true,false,false => 130
  | false,true,false => 48
  | true,true,false => 68
  | false,false,true => 8
  | true,false,true => 0
  | false,true,true => 9
  | true,true,true => 0
def maskB (a b c : Bool) : Nat :=
  match a,b,c with
  | false,false,false => 48
  | true,false,false => 48
  | false,true,false => 8
  | true,true,false => 9
  | false,false,true => 130
  | true,false,true => 68
  | false,true,true => 0
  | true,true,true => 0
def colors (m : Nat) : Bool :=
  exclusive (m.testBit 0) (m.testBit 1) (m.testBit 2) (m.testBit 4) &&
  exclusive (m.testBit 3) (m.testBit 5) (m.testBit 6) (m.testBit 7)
theorem colorA (a b c : Bool) : colors (maskA a b c) = true := by
  cases a <;> cases b <;> cases c <;> decide
theorem colorB (a b c : Bool) : colors (maskB a b c) = true := by
  cases a <;> cases b <;> cases c <;> decide
theorem cubic_distrib (a b c d : Bool) :
    Bool.xor (a && b && c) (a && b && d) =
    (a && b && Bool.xor c d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> rfl
theorem cx_involution (a b : Bool) : Bool.xor a (Bool.xor a b) = b := by
  cases a <;> cases b <;> rfl
#print axioms exclusive_mux
#print axioms executed_same
#print axioms colorA
#print axioms colorB
#print axioms cubic_distrib
#print axioms cx_involution
end FrameMux
