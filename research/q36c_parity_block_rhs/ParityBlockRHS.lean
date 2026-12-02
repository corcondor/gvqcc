import Std
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace ParityBlockRHS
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
def conv (a b : Poly) (n : Nat) : Poly :=
  (List.range n).map (fun i =>
    (List.range (i+1)).foldl (fun s j => plus s (times (atC a j) (atC b (i-j)))) [])
def a1 := atC initial 1
def a2 := atC initial 2
def g2 := plus a2 (frob a1 2)
def g3 := plus (atC initial 3) (times a1 (frob a1 2))
def g4 := plus (plus (atC initial 4) (frob g2 2)) (times (frob a1 2) a2)
def update (p : Poly) (i j : Nat) (g : Coeff) : Poly :=
  p.set i (plus (atC p i) (times (atC p (i-2*j)) (frob g 2)))
def afterOdd : Poly :=
  ([(9,1,a1),(9,2,g2),(7,1,a1),(5,2,g2),(5,1,a1),
    (7,3,g3),(7,2,g2),(9,4,g4),(9,3,g3)] : List (Nat × Nat × Coeff)).foldl
    (fun p (i,j,g) => update p i j g) initial
def afterEven : Poly :=
  ([(8,1,a1),(6,2,g2),(6,1,a1),(8,3,g3),(8,2,g2),
    (6,3,g3),(8,4,g4)] : List (Nat × Nat × Coeff)).foldl
    (fun p (i,j,g) => update p i j g) afterOdd
def output : Poly := ((afterEven.set 2 g2).set 3 g3).set 4 g4
def oneMod (p : Poly) : Bool :=
  same (atC p 0) [0] && (List.range 9).all (fun i => (atC p (i+1)).isEmpty)
theorem block_reciprocal : oneMod (conv initial output 10) = true := by decide

-- Exact formal division of degree <=10 numerator by monic degree 9 divisor.
-- Independent formal variables in radix 32 exponents.
def num : Poly := (List.range 11).map (fun i => [32^i])
def den : Poly := (List.range 9).map (fun i => [32^(11+i)]) ++ [[0]]
def q1 := atC num 10
def q0 := plus (atC num 9) (times q1 (atC den 8))
def qr : Poly := [q0,q1]
def remn : Poly := (List.range 9).map (fun i =>
  plus (atC num i) (plus (times q0 (atC den i))
    (if i=0 then [] else times q1 (atC den (i-1)))))
def rebuild : Poly := (List.range 11).map (fun i =>
  plus (atC (conv qr den 11) i) (atC remn i))
theorem monic_division_certificate :
    (List.range 11).all (fun i => same (atC rebuild i) (atC num i)) = true := by decide

-- Verify all scalar coefficient identities for actual evaluation plans.
def gfLoop : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1,a,b => Nat.xor (if b % 2 = 1 then a else 0)
      (gfLoop n (Nat.xor (a*2) (if a.testBit 11 then 4179 else 0)) (b/2))
def gf (a b : Nat) := gfLoop 12 a b
def powF (a n : Nat) := (List.range n).foldl (fun z _ => gf z a) 1
def lag3 : List (List Nat) := [[1,2088,2089],[0,4047,4046],[0,2023,2023]]
def lag4 : List (List Nat) := [[1,2022,0,2023],[0,1,2023,2023],[0,2089,4046,2023],[0,4046,2089,2023]]
def lag10 : List (List Nat) := [[1,3076,4047,2161,544,544,0,3003,3567,3567],[0,1,3077,970,3003,2459,3003,3003,0,3567],[0,840,1202,41,1656,2030,1829,3003,1951,3396],[0,624,2053,2962,3336,3157,3230,3003,2779,3396],[0,1323,2084,1083,2891,1473,3658,3003,1736,1159],[0,3053,2542,3968,2939,3706,1521,3003,591,1159],[0,3314,2356,2858,3233,1303,2415,3003,1075,445],[0,2249,202,145,2914,3756,724,3003,1422,445],[0,2357,2612,1865,3454,1304,0,0,2495,1425],[0,3829,3453,1865,2150,1304,0,0,3118,1425]]
def lag10actual : List (List Nat) := lag10
def transCoeff (L : List (List Nat)) (i j k : Nat) : Nat :=
  (List.range L.length).foldl (fun z t =>
    Nat.xor z (gf (gf (powF t (1-i)) ((L.getD t []).getD j 0)) (powF t k))) 0
def midCheck (L : List (List Nat)) : Bool :=
  (List.range 2).all (fun i => (List.range L.length).all (fun j =>
    (List.range (L.length-1)).all (fun k =>
      transCoeff L i j k == (if i+j=k+1 then 1 else 0))))
theorem even_middle_coefficients : midCheck lag3 = true := by decide
theorem odd_middle_coefficients : midCheck lag4 = true := by decide
def evalCoeff (L : List (List Nat)) (i j k : Nat) : Nat :=
  (List.range L.length).foldl (fun z t =>
    Nat.xor z (gf (powF t (i+j)) ((L.getD t []).getD k 0))) 0
theorem low_product_coefficients :
    (List.range 2).all (fun i => (List.range 9).all (fun j =>
      (List.range 9).all (fun k =>
        evalCoeff lag10actual i j k == (if i+j=k then 1 else 0)))) = true := by decide

theorem hmr_repayment (m a b c : Bool) :
  (m && Bool.xor a (Bool.xor b c)) =
  Bool.xor (m && a) (Bool.xor (m && b) (m && c)) := by
  cases m <;> cases a <;> cases b <;> cases c <;> decide
theorem counts :
  (2+3+4+1+3)*42=546 ∧ (1+10+13)*42=1008 ∧
  (1+17+16)*42=1428 ∧ 261+24=285 ∧ 285<287 := by decide
#print axioms block_reciprocal
#print axioms monic_division_certificate
#print axioms even_middle_coefficients
#print axioms odd_middle_coefficients
#print axioms low_product_coefficients
#print axioms hmr_repayment
#print axioms counts
end ParityBlockRHS
