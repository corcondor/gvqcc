import Std
set_option autoImplicit false
namespace Trace4

def timesX (a : Nat) : Nat := if a.testBit 5 then Nat.xor (2*a) 67 else 2*a
def multiply (a b : Nat) : Nat → Nat
  | 0 => 0
  | k+1 => Nat.xor (if b % 2 = 1 then a else 0) (multiply (timesX a) (b/2) k)
def mul (a b : Nat) : Nat := multiply a b 6
def inv (x : Nat) : Nat := ([0,1,33,62,49,43,31,44,57,37,52,28,46,40,22,25,61,54,51,39,26,35,14,24,23,15,20,34,11,53,45,6,63,2,27,21,56,9,50,19,13,47,48,5,7,30,12,41,42,4,38,18,10,29,17,60,36,8,59,58,55,16,3,32] : List Nat)[x]!
def alpha (x : Nat) : Nat := ([0,33,16,49,8,41,24,57,4,37,20,53,12,45,28,61,2,35,18,51,10,43,26,59,6,39,22,55,14,47,30,63,1,32,17,48,9,40,25,56,5,36,21,52,13,44,29,60,3,34,19,50,11,42,27,58,7,38,23,54,15,46,31,62] : List Nat)[x]!
def trace (x : Nat) : Nat :=
  let y := mul x x
  let z := mul y y
  let u := mul z z
  let v := mul u u
  let w := mul v v
  Nat.xor x (Nat.xor y (Nat.xor z (Nat.xor u (Nat.xor v w))))
def xorList (xs : List Bool) : Bool := xs.foldl Bool.xor false
def dot (a b : Nat) : Bool :=
  xorList ((List.range 6).map (fun i => a.testBit i && b.testBit i))
def embed (x : Nat) : Nat :=
  ([2,20,1,6,8,34] : List Nat).zipIdx.foldl
    (fun s (a,i) => if x.testBit i then Nat.xor s a else s) 0
def decode (x : Nat) : Nat :=
  ([54,16,1,20,8,32] : List Nat).zipIdx.foldl
    (fun s (a,i) => if dot x a then s+2^i else s) 0

def phase (x : Nat) : Bool :=
  let a := x.testBit 0; let b := x.testBit 1
  let c := x.testBit 2; let d := x.testBit 3
  let e := x.testBit 4; let f := x.testBit 5
  let p := a && b
  let q := (Bool.xor c e) && (Bool.xor c d)
  let r := (Bool.xor e q) && f
  let s := xorList [c,d,r] && xorList [d,e,f]
  xorList [a,e,p,q,r,a&&d,a&&e,a&&r,a&&s,b&&e,b&&q,b&&s,
           c&&d,c&&q,c&&r,d&&f,d&&p,e&&f,p&&q,p&&r,p&&s]

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem inverse_table : ∀ x : Fin 64,
    if x.val = 0 then inv x.val = 0 else mul x.val (inv x.val) = 1 := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem trace_bit : ∀ x : Fin 64, trace x.val = (if x.val.testBit 5 then 1 else 0) := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem chart_inverse : ∀ x : Fin 64, embed (decode x.val) = x.val ∧ decode (embed x.val) = x.val := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem four_product_phase : ∀ x : Fin 64, phase x.val = (inv (embed x.val)).testBit 5 := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem masked_trace : ∀ m n : Fin 64,
    (if m.val = 0 then false else phase (decode (mul (inv (alpha m.val)) n.val))) =
      dot m.val (inv n.val) := by decide

theorem hmr_repay (p m : Bool) : Bool.xor (m && p) (m && p) = false := by
  cases p <;> cases m <;> decide
theorem phase_debts (a b c d m n p q : Bool) :
    Bool.xor (xorList [a&&m,b&&n,c&&p,d&&q]) (xorList [a&&m,b&&n,c&&p,d&&q]) = false := by
  cases xorList [a&&m,b&&n,c&&p,d&&q] <;> rfl
theorem expected_numerator : (6 : Nat)*63 = 4*63 + 126 := by decide
theorem local_cost_numerator : (19 : Nat)*64+4*63 = 1468 := by decide
#print axioms inverse_table
#print axioms trace_bit
#print axioms chart_inverse
#print axioms four_product_phase
#print axioms masked_trace
#print axioms hmr_repay
#print axioms phase_debts
#print axioms expected_numerator
#print axioms local_cost_numerator
end Trace4
