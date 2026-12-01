import Std
set_option maxHeartbeats 0
set_option maxRecDepth 8192
namespace MixedTrace4

def mulLoop : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | k+1, a, b => (if b % 2 == 1 then a else 0) ^^^ mulLoop k (if a ≥ 32 then (2*a) ^^^ 67 else 2*a) (b/2)
def mul6 (a b : Nat) := mulLoop 6 a b
def traceLoop : Nat → Nat → Nat
  | 0, _ => 0
  | k+1, a => a ^^^ traceLoop k (mul6 a a)
def invTable : List Nat := [0,1,33,62,49,43,31,44,57,37,52,28,46,40,22,25,61,54,51,39,26,35,14,24,23,15,20,34,11,53,45,6,63,2,27,21,56,9,50,19,13,47,48,5,7,30,12,41,42,4,38,18,10,29,17,60,36,8,59,58,55,16,3,32]
theorem inverse_certificate :
  (List.range 64).all (fun x => if x == 0 then invTable[x]! == 0 else mul6 x invTable[x]! == 1) = true := by decide
theorem trace_certificate :
  (List.range 64).map (traceLoop 6) = (List.range 64).map (fun x => x/32) := by decide

def dot : List Nat → Nat → Nat
  | [], _ => 0
  | x::xs, m => (if m % 2 == 1 then x else 0) ^^^ dot xs (m/2)
def inputCols : List Nat := [18446744073709551615,12297829382473034410,14757395258967641292,17361641481138401520,18374966859414961920,18446462603027742720,18446744069414584320]
def steps : List (Nat × Nat) := [(109,38),(215,251),(121,487),(937,570)]
def extend (xs : List Nat) (ab : Nat × Nat) := xs ++ [dot xs ab.1 &&& dot xs ab.2]
def features := steps.foldl extend inputCols
theorem four_products :
  features = inputCols ++ [9331779640330043970,1739657477546311875,3380998296358920,5190856277970916610] := by decide

def pairs : List (Nat × Nat) := [(0,2),(0,3),(0,4),(0,5),(0,8),(1,2),(1,5),(1,6),(1,7),(2,4),(2,6),(2,7),(2,9),(3,8),(3,9),(4,8),(4,9),(6,8)]
def singletons : List Nat := [0,3,6,7]
def f (j : Nat) := features[j+1]!
def poly := ([18446744073709551615] ++ singletons.map f ++ pairs.map (fun (i,j) => f i &&& f j)).foldl (fun a b => a ^^^ b) 0
theorem four_product_phase :
  poly = 11350626120055601084 := by decide
theorem field_phase :
  (List.range 64).all (fun x => ((poly / 2^x) % 2) == traceLoop 6 invTable[x]!) = true := by decide
theorem repayment (a b m : Bool) : Bool.xor (m && a && b) (m && (a && b)) = false := by
  cases a <;> cases b <;> cases m <;> decide
theorem paid_gain : (6:Nat)*63 - 4*63 = 126 := by decide
#print axioms inverse_certificate
#print axioms trace_certificate
#print axioms four_products
#print axioms four_product_phase
#print axioms field_phase
#print axioms repayment
#print axioms paid_gain
end MixedTrace4
