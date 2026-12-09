import Lean
set_option maxRecDepth 100000
set_option maxHeartbeats 0

-- Original circuit builder: Syed Asad Ali. Apache-2.0.
-- Concrete decoder-table certificate, not a full circuit reachability proof.
namespace TensorDecoder
def pack (x : Nat) (ws : List Nat) : Nat :=
  (ws.zipIdx).foldl (fun a p => a + if x.testBit p.1 then 2^p.2 else 0) 0
def terms : List (Nat × Nat) :=
  [(26367,57312),(48735,4),(24495,40953),(14748,40959),(49200,3840),(61680,65280),(65535,22873),(59355,24)]
def decode (x : Nat) : Bool :=
  terms.foldl (fun b p => Bool.xor b
    (p.1.testBit (pack x [0,1,3,7]) && p.2.testBit (pack x [2,4,5,6]))) false
def care : Nat := 109434806541714458533837581379067932352058905908443100884331521013637011341311
def truth : Nat := 108558396902728368049508714297724793522401835879546902981133593412778645888204
theorem concrete_care :
    (List.range 256).all (fun x => !care.testBit x || (decode x == truth.testBit x)) = true := by decide

def affine (mask x : Nat) : Bool :=
  (List.range 4).foldl (fun b i => Bool.xor b (mask.testBit i && x.testBit i)) (mask.testBit 4)
def canonical (a : Nat) (groups : List (List Nat)) (x : Nat) : Bool :=
  groups.foldl (fun b g => Bool.xor b (g.all (fun m => affine m x))) (affine a x)
def factors : List (Nat × Nat × List (List Nat)) :=
 [(4,0,[[17,2,20,24]]),(24,0,[[5,6,8],[5,6]]),(3840,8,[[4,8]]),
 (14748,6,[[9,12]]),(22873,19,[[2,4]]),(24495,20,[[9,4]]),
 (26367,24,[[3,8]]),(40953,19,[[3,12]]),(40959,16,[[3,4,8]]),
 (48735,16,[[1,2,8],[9,12],[2,8]]),(49200,4,[[10,4]]),
 (57312,8,[[9,2,4],[3,4]]),(59355,22,[[13,6]]),
 (61680,4,[]),(65280,8,[]),(65535,16,[])]
theorem concrete_factors :
    factors.all (fun t => (List.range 16).all (fun x => canonical t.2.1 t.2.2 x == t.1.testBit x)) = true := by decide
theorem hmr_repayment (v m : Bool) : Bool.xor (v && m) (m && v) = false := by
  cases v <;> cases m <;> decide
#print axioms concrete_care
#print axioms concrete_factors
#print axioms hmr_repayment
end TensorDecoder
