set_option maxRecDepth 65536
set_option maxHeartbeats 0
/-! Five sequential nonlinear features and a quadratic phase over GF(64).
Finite certificate for all source words and classical masks. Local identities only.
-/
namespace FiveProductTrace
def bx (a b : Bool) : Bool := a != b
def mulStep (a : Nat) : Nat :=
  if a.testBit 5 then ((2*a) ^^^ 67) else 2*a
def mulLoop : Nat → Nat → Nat → Nat → Nat
  | 0, _, _, z => z
  | n+1, a, b, z => mulLoop n (mulStep a) (b/2) (if b.testBit 0 then z ^^^ a else z)
def mul (a b : Nat) : Nat := mulLoop 6 a b 0
def inv (a : Nat) : Nat := (List.range 64).foldl (fun z b => if mul a b == 1 then b else z) 0
def trace (a : Nat) : Nat :=
  ((List.range 6).foldl (fun (p : Nat × Nat) _ => (p.1 ^^^ p.2, mul p.2 p.2)) (0,a)).1
def parity (n : Nat) : Bool := (List.range 12).foldl (fun s i => bx s (n.testBit i)) false
def pairs : List (Nat × Nat) := [(17,116),(141,31),(132,14),(52,922),(848,391)]
def features (x : Nat) : Nat :=
  (pairs.zipIdx).foldl (fun f (p,i) =>
      if parity (f &&& p.1) && parity (f &&& p.2) then f ||| (1 <<< (i+7)) else f)
    (1 ||| (x <<< 1))
def terms : List (List Nat) := [[],[0],[3],[4],[7],[9],[0,2],[0,4],[0,6],[0,7],[0,8],[0,9],[1,2],[1,3],[1,4],[1,9],[1,10],[2,7],[2,9],[3,4],[3,10],[4,5],[4,10],[5,7],[5,9],[6,10],[9,10]]
def phase (x : Nat) : Bool :=
  let f := features x
  terms.foldl (fun s js => bx s (js.all (fun j => f.testBit (j+1)))) false
theorem exhaustive_phase : (List.range 64).all (fun x => phase x == (trace (inv x) == 1)) = true := by decide
theorem count_five : pairs.length = 5 := by decide
theorem exact_uniform_paid : 64*5*63 = 20160 := by decide
theorem uniform_saving : 64*6*63 - 64*5*63 = 4032 := by decide
theorem erase_product (a b m : Bool) : bx (m && (a && b)) (m && a && b) = false := by
  cases a <;> cases b <;> cases m <;> decide
theorem erase_product_in_phase (p a b m : Bool) :
    bx (bx p (m && (a && b))) (m && a && b) = p := by
  cases p <;> cases a <;> cases b <;> cases m <;> decide
#print axioms exhaustive_phase
#print axioms count_five
#print axioms exact_uniform_paid
#print axioms uniform_saving
#print axioms erase_product
#print axioms erase_product_in_phase
end FiveProductTrace
