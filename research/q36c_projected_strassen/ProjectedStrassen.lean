import Std
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace ProjectedStrassen

def add (a b : Bool) : Bool := Bool.xor a b
def mul (a b : Bool) : Bool := a && b

-- Four characteristic-two Strassen identities in Boolean scalar semantics.
theorem strassen (a b c d e f g h : Bool) :
    let p1 := mul (add a d) (add e h)
    let p2 := mul (add c d) e
    let p3 := mul a (add f h)
    let p4 := mul d (add g e)
    let p5 := mul (add a b) h
    let p6 := mul (add c a) (add e f)
    let p7 := mul (add b d) (add g h)
    add (add p1 p4) (add p5 p7) = add (mul a e) (mul b g) ∧
    add p3 p5 = add (mul a f) (mul b h) ∧
    add p2 p4 = add (mul c e) (mul d g) ∧
    add (add p1 p2) (add p3 p6) = add (mul c f) (mul d h) := by
  cases a <;> cases b <;> cases c <;> cases d <;>
    cases e <;> cases f <;> cases g <;> cases h <;> decide

-- Ring coefficient certificate: 16 independent formal bilinear monomials.
def outer (a b : Nat) : Nat :=
  (List.range 4).foldl (fun z i =>
    (List.range 4).foldl (fun v j =>
      if Nat.testBit a i && Nat.testBit b j then Nat.xor v (2^(4*i+j)) else v) z) 0
def xorN (a b : Nat) : Nat := Nat.xor a b
theorem formal_strassen :
    let p1 := outer 9 9
    let p2 := outer 12 1
    let p3 := outer 1 10
    let p4 := outer 8 5
    let p5 := outer 3 8
    let p6 := outer 5 3
    let p7 := outer 10 12
    xorN (xorN p1 p4) (xorN p5 p7) = xorN (outer 1 1) (outer 2 4) ∧
    xorN p3 p5 = xorN (outer 1 2) (outer 2 8) ∧
    xorN p2 p4 = xorN (outer 4 1) (outer 8 4) ∧
    xorN (xorN p1 p2) (xorN p3 p6) = xorN (outer 4 2) (outer 8 8) := by decide

theorem adjugate_bool (a b c d p q : Bool) :
    let det := add (mul a d) (mul b c)
    let r := add (mul a p) (mul b q)
    let s := add (mul c p) (mul d q)
    add (mul d r) (mul b s) = mul det p ∧
    add (mul c r) (mul a s) = mul det q := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases p <;> cases q <;> decide

theorem erase_mask (mask p q : Bool) :
    mul mask (add p q) = add (mul mask p) (mul mask q) := by
  cases mask <;> cases p <;> cases q <;> decide

theorem borrow_restore (x v : Bool) :
    add (add x v) v = x := by cases x <;> cases v <;> decide

def gmul : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b =>
    Nat.xor (if b % 2 = 1 then a else 0)
      (gmul n (if a < 2048 then a * 2 else Nat.xor (a * 2) 4179) (b / 2))
def mulF (a b : Nat) : Nat := gmul 12 a b
def rowParity (x r : Nat) : Bool :=
  (List.range 12).foldl (fun acc i => Bool.xor acc (Nat.testBit x i && Nat.testBit r i)) false
def projected (rows : List Nat) (x : Nat) : Nat :=
  rows.foldr (fun r z => (if rowParity x r then 1 else 0) + 2*z) 0
def synth (terms : List (Nat × Nat × Nat)) (i j : Nat) : Nat :=
  terms.foldl (fun acc t => if Nat.testBit t.1 i && Nat.testBit t.2.1 j then Nat.xor acc t.2.2 else acc) 0
def check (rows : List Nat) (terms : List (Nat × Nat × Nat)) : Bool :=
  (List.range 12).all (fun i => (List.range 12).all (fun j =>
    synth terms i j == projected rows (mulF (2^i) (2^j))))
def t1 : List (Nat × Nat × Nat) := [(1,2048,1),(2,1024,1),(4,512,1),(8,256,1),(16,128,1),(32,64,1),(64,2080,1),(128,1040,1),(256,2568,1),(512,1284,1),(1024,642,1),(2048,2369,1)]
def t2 : List (Nat × Nat × Nat) := [(1,1568,3),(3136,2048,1),(3137,3616,2),(3138,784,3),(2176,1024,1),(1218,1808,2),(1220,2440,3),(256,512,1),(1476,2952,2),(2440,1220,3),(512,256,1),(2952,1476,2),(784,2658,3),(1024,128,1),(1808,2786,2),(1568,1329,3),(2048,64,1),(3616,1393,2)]
def t3 : List (Nat × Nat × Nat) := [(321,2048,7),(272,466,5),(2016,604,1),(81,2514,2),(1697,2652,4),(1776,910,3),(722,1024,7),(1472,2281,5),(3712,302,1),(1810,3305,2),(3154,1326,4),(2880,2503,3),(1204,512,7),(3440,1140,5),(2976,2199,1),(2500,1652,2),(3860,2711,4),(1744,3299,3),(2088,256,7),(3056,570,5),(160,3147,1),(984,826,2),(2184,3403,4),(2896,3697,3)]
def t4 : List (Nat × Nat × Nat) := [(3617,211,9),(2656,3422,3),(1089,3469,10),(1689,1779,14),(880,1374,2),(1513,941,12),(2232,1568,1),(2320,2048,6),(424,3616,7),(2778,105,9),(1968,3759,3),(3434,3782,10),(1786,889,14),(2584,2735,2),(3298,2518,12),(3104,784,1),(3496,1024,6),(392,1808,7),(3708,52,9),(920,1879,3),(3556,1891,10),(3164,2492,14),(3208,1367,2),(212,3307,12),(544,2440,1),(3856,512,6),(3376,2952,7)]
def t6 : List (Nat × Nat × Nat) := [(1177,3274,29),(2296,356,9),(3169,3502,20),(365,2064,22),(744,1132,14),(901,3196,24),(3753,762,50),(900,3336,63),(3373,4082,13),(2909,1568,1),(2452,2048,57),(713,3616,56),(32,2872,58),(1176,3518,18),(1208,1670,40),(166,1637,29),(824,2226,9),(926,3799,20),(762,3080,22),(3336,2614,14),(4082,1598,24),(2214,2429,50),(3352,1668,63),(1470,4089,13),(2810,784,1),(808,1024,57),(2514,1808,56),(1584,3484,58),(588,1759,18),(1148,2883,40)]
theorem projected1 : check [2048] t1 = true := by decide
theorem projected2 : check [1568,2048] t2 = true := by decide
theorem projected3 : check [2048,466,604] t3 = true := by decide
theorem projected4 : check [211,2942,1374,2048] t4 = true := by decide
theorem projected6 : check [1304,2794,1670,356,2514,3290] t6 = true := by decide
theorem resource :
    t1.length = 12 ∧ t2.length = 18 ∧ t3.length = 24 ∧ t4.length = 27 ∧ t6.length = 30 ∧
    7*42+12 = 306 ∧ 8*42-306 = 30 ∧
    (9*8+8)*42 = 3360 ∧ 6*(7*42)+3*(7*42+12)+8*42 = 3018 := by decide

#print axioms strassen
#print axioms formal_strassen
#print axioms adjugate_bool
#print axioms erase_mask
#print axioms borrow_restore
#print axioms projected1
#print axioms projected2
#print axioms projected3
#print axioms projected4
#print axioms projected6
#print axioms resource
end ProjectedStrassen
