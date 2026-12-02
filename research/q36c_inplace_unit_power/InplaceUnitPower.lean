import Std
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace InplaceUnitPower

-- Formal F2-polynomial coefficients, monomial exponents in radix 32.
-- For these truncated identities the maximum exponent is 9, so no carry.
abbrev Coeff := List Nat
abbrev Poly := List Coeff
def toggle (xs : Coeff) (x : Nat) : Coeff :=
  if xs.contains x then xs.filter (· != x) else x :: xs
def plus (a b : Coeff) : Coeff := b.foldl toggle a
def times (a b : Coeff) : Coeff :=
  a.foldl (fun s x => b.foldl (fun t y => toggle t (x+y)) s) []
def frob (a : Coeff) (k : Nat) : Coeff := a.map (· * k)
def same (a b : Coeff) : Bool := a.length == b.length && a.all (fun x => b.contains x)
def atC (p : Poly) (i : Nat) : Coeff := p.getD i []
def initial : Poly := [[0]] ++ (List.range 9).map (fun i => [32^i])
def conv (a b : Poly) : Poly :=
  (List.range 10).map (fun i =>
    (List.range (i+1)).foldl (fun s j => plus s (times (atC a j) (atC b (i-j)))) [])
def unitStep (p : Poly) (k : Nat) : Poly :=
  (List.range 10).reverse.foldl (fun v i =>
    let c := (List.range (i/k)).foldl (fun z j =>
      plus z (times (atC v (i-k*(j+1))) (frob (atC v (j+1)) k))) (atC v i)
    v.set i c) p
def oneMod (p : Poly) : Bool :=
  same (atC p 0) [0] && (List.range 9).all (fun i => (atC p (i+1)).isEmpty)

theorem odd_power_reciprocal_certificate :
    oneMod (conv initial (unitStep (unitStep initial 2) 4)) = true := by decide

-- New one-word streaming schedule: symbolic state contains nine original
-- coefficients, implicit 1 at position zero, and the one scratch word.
def a1 : Coeff := atC initial 1
def a2 : Coeff := atC initial 2
def g2 : Coeff := plus a2 (frob a1 2)
def g4 : Coeff := plus (plus (atC initial 4) (frob g2 2))
                           (times (frob a1 2) a2)
def g3 : Coeff := plus (atC initial 3) (times a1 (frob a1 2))
def update (p : Poly) (i j : Nat) (g : Coeff) : Poly :=
  p.set i (plus (atC p i) (times (atC p (i-2*j)) (frob g 2)))
def streamFirst : Poly :=
  ([(9,1,a1),(9,2,g2),(9,4,g4),(8,1,a1),(8,2,g2),(8,4,g4),(6,1,a1)] :
    List (Nat × Nat × Coeff)).foldl (fun p (i,j,g) => update p i j g) initial
def streamSecond : Poly :=
  ([(9,3,g3),(8,3,g3),(7,1,a1),(7,2,g2),(7,3,g3),(6,2,g2),
    (6,3,g3),(5,1,a1),(5,2,g2)] : List (Nat × Nat × Coeff)).foldl
      (fun p (i,j,g) => update p i j g) (streamFirst.set 4 g4)
def streamResult : Poly := ((streamSecond.set 3 g3).set 2 g2)
theorem streaming_reciprocal_certificate :
    oneMod (conv initial streamResult) = true := by decide
theorem streaming_equals_odd_power :
    (List.range 10).all (fun i => same (atC streamResult i)
      (atC (unitStep (unitStep initial 2) 4) i)) = true := by decide
theorem retired_a3 :
    same (plus g3 (times a1 (frob a1 2))) (atC initial 3) = true := by decide
theorem retired_a4 :
    same (plus (plus g4 (frob g2 2)) (times (frob a1 2) a2))
       (atC initial 4) = true := by decide

theorem hmr_xor (m a b : Bool) :
    (m && Bool.xor a b) = Bool.xor (m && a) (m && b) := by
  cases m <;> cases a <;> cases b <;> decide

def gfLoop : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1,a,b => Nat.xor (if b % 2 == 1 then a else 0)
      (gfLoop n (Nat.xor (a*2) (if a.testBit 11 then 4179 else 0)) (b/2))
def gf (a b : Nat) := gfLoop 12 a b
def gfPow (a n : Nat) : Nat := (List.range n).foldl (fun z _ => gf z a) 1
def b8 : List Nat := [1,937,1198]
def b68 : List Nat := [1,937,1198,396,1510,1007]
def embed (a : Nat) (bs : List Nat) : Nat :=
  (List.range bs.length).foldl (fun z i => if a.testBit i then Nat.xor z (bs.getD i 0) else z) 0
def t8 : List (Nat × Nat × Nat) := [(1,1,7),(2,2,5),(4,4,1),(3,3,2),(5,5,4),(6,6,3)]
def tensor (i j : Nat) : Nat :=
  t8.foldl (fun z t => if t.1.testBit i && t.2.1.testBit j then Nat.xor z t.2.2 else z) 0
theorem gf8_tensor :
    (List.range 3).all (fun i => (List.range 3).all (fun j =>
       embed (tensor i j) b8 == gf (b8.getD i 0) (b8.getD j 0))) = true := by decide
theorem tower_norm_constants :
    Nat.xor 396 (gfPow 396 8) = 1798 ∧ gfPow 396 9 = 937 := by decide
theorem resource :
    (16+6)*42=924 ∧ 16*42=672 ∧ 261+12≤287 ∧ 261+24≤287 ∧
    451625968-709938+441060=451357090 ∧
    316055*512+240 = 161820400 := by decide
#print axioms odd_power_reciprocal_certificate
#print axioms streaming_reciprocal_certificate
#print axioms streaming_equals_odd_power
#print axioms retired_a3
#print axioms retired_a4
#print axioms hmr_xor
#print axioms gf8_tensor
#print axioms tower_norm_constants
#print axioms resource
end InplaceUnitPower
