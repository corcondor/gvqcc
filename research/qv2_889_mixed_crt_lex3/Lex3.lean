/- Local truth-table certificate for the 225 three-wire islands of QV2 #556.
   All operations in these islands are phase-free permutations.
   This does not certify the decoder, integration, or mixed-CRT kernel. -/
set_option maxRecDepth 8192
set_option maxHeartbeats 2000000
namespace QV2Lex3

abbrev Gate := Nat × Nat × Nat × Nat
def bit (x i : Nat) : Bool := x / (2^i) % 2 == 1
def flip (x i : Nat) : Nat := if bit x i then x - 2^i else x + 2^i
def step (x : Nat) (g : Gate) : Nat :=
  let (op,a,b,c) := g
  if op == 17 then flip x a
  else if op == 33 then if bit x a then flip x b else x
  else if op == 34 then if bit x a == bit x b then x else flip (flip x a) b
  else if op == 49 then if bit x a && bit x b then flip x c else x
  else x
def run (gs : List Gate) (x : Nat) : Nat := gs.foldl step x

def old (a b c : Nat) : List Gate :=
 [(49,a,b,c),(17,a,0,0),(17,b,0,0),(33,b,a,0),(33,b,c,0),
  (33,a,b,0),(33,a,c,0),(33,c,b,0),(33,c,a,0),(17,a,0,0),
  (17,c,0,0),(17,a,0,0),(33,b,c,0),(34,a,b,0),(34,c,a,0),
  (17,a,0,0),(17,b,0,0),(49,a,b,c),(17,a,0,0),(17,b,0,0),
  (33,a,c,0),(34,a,b,0),(33,c,b,0),(17,c,0,0),(17,a,0,0),
  (17,b,0,0),(33,a,c,0),(34,c,a,0),(17,a,0,0),(17,b,0,0),
  (49,a,b,c),(17,a,0,0),(17,b,0,0),(33,a,c,0),(33,c,a,0),(17,b,0,0)]
def a1 : List Gate := [(49,0,1,2),(33,2,0,0),(34,0,1,0),(17,0,0,0),(49,1,2,0),(49,0,2,1)]
def a2 : List Gate := [(34,1,2,0),(49,1,2,0),(33,0,1,0),(17,2,0,0),(49,0,1,2),(49,0,2,1)]
def a3 : List Gate := [(49,0,1,2),(33,2,1,0),(34,0,1,0),(17,1,0,0),(49,0,2,1),(49,1,2,0)]
def a4 : List Gate := [(49,0,2,1),(33,1,0,0),(34,0,2,0),(17,0,0,0),(49,1,2,0),(49,0,1,2)]
def a5 : List Gate := [(49,0,2,1),(33,1,2,0),(34,0,2,0),(17,2,0,0),(49,0,1,2),(49,1,2,0)]
def a6 : List Gate := [(34,1,2,0),(49,1,2,0),(33,0,2,0),(17,1,0,0),(49,0,2,1),(49,0,1,2)]
def check (p q : List Gate) : Bool := (List.range 8).all (fun x => run p x == run q x)

theorem cert1 : check (old 1 2 0) a1 = true := by decide
theorem cert2 : check (old 1 0 2) a2 = true := by decide
theorem cert3 : check (old 0 2 1) a3 = true := by decide
theorem cert4 : check (old 2 1 0) a4 = true := by decide
theorem cert5 : check (old 0 1 2) a5 = true := by decide
theorem cert6 : check (old 2 0 1) a6 = true := by decide
theorem resource_delta : 225 * (36 - 6) = (6750 : Nat) := by decide
#print axioms cert1
#print axioms cert2
#print axioms cert3
#print axioms cert4
#print axioms cert5
#print axioms cert6
end QV2Lex3
