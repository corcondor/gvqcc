import Init
namespace MixedCRT659
def bx (a b : Bool) : Bool := a != b
def step (a w : Bool) (v : Bool × Bool) : Bool × Bool :=
  (bx (a && v.1) (w && v.2), v.1)
theorem last_zero (a p q : Bool) :
    (step a false (p,q)).1 = (a && (step a false (p,q)).2) := by
  cases a <;> cases p <;> cases q <;> decide
theorem first_zero (a p q : Bool) :
    step a false (p,q) = (a && p,p) := by
  cases a <;> cases p <;> cases q <;> decide
theorem second_zero (a b w p q : Bool) :
    step b false (step a w (p,q)) =
    (b && bx (a && p) (w && q), bx (a && p) (w && q)) := by
  cases a <;> cases b <;> cases w <;> cases p <;> cases q <;> decide
theorem hmr_debt (m a b : Bool) :
    bx (m && bx a b) (m && a) = (m && b) := by
  cases m <;> cases a <;> cases b <;> decide
theorem paid_accounting :
    130 * 42 = (5460 : Nat) ∧
    (28+27)*2*42+(2+3+3)*99 = 5412 ∧
    5460-5412 = (48 : Nat) ∧
    319*42-(138*42+5412) = (2190 : Nat) ∧
    9*3+15 = (42 : Nat) := by decide
set_option maxRecDepth 100000
set_option maxHeartbeats 0
def gfStep (a : Nat) : Nat :=
  if a.testBit 11 then Nat.xor (a*2) 0x1053 else a*2
def gmAux : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b => Nat.xor (if b % 2 = 1 then a else 0) (gmAux n (gfStep a) (b/2))
def gm (a b : Nat) : Nat := gmAux 12 a b
def tensor : List (Nat × Nat) := [
  (1809,373),(3920,2913),(2113,2580),(3617,2688),(2656,1963),(1089,3371),
  (2863,1957),(1776,3727),(3551,2346),(3887,2188),(480,2587),(3791,663),
  (2013,556),(2630,1392),(3483,1884),(3277,2354),(102,501),(3243,2247),
  (2427,3664),(3014,3293),(701,653),(3931,3251),(966,2106),(3229,1161),
  (1960,2565),(1056,1363),(904,3926),(1517,64),(3866,467),(2807,403),
  (2855,421),(1526,3444),(3793,3281),(1727,1214),(2730,449),(3093,1407),
  (2165,2109),(70,1371),(2099,3430),(2494,3408),(406,1289),(2088,2137)]
def checkPair (i j : Nat) : Bool :=
  (tensor.foldl (fun z t =>
    if t.1.testBit i && t.1.testBit j then Nat.xor z t.2 else z) 0) == gm (2^i) (2^j)
theorem field_basis_certificate :
    (List.range 12).all (fun i => (List.range 12).all (fun j => checkPair i j)) = true := by decide
#print axioms last_zero
#print axioms first_zero
#print axioms second_zero
#print axioms hmr_debt
#print axioms paid_accounting
#print axioms field_basis_certificate
end MixedCRT659
