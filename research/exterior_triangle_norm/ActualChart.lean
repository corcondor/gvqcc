import Lean
namespace ActualNormChart
def base : Array Nat := #[1,2,4,8,16,32,64,128,256,512,1024,2048]
def gates : List (Nat × Nat) :=
  [(2,8),(11,0),(5,4),(5,0),(7,8),(7,9),(7,6),(4,1),
   (0,1),(9,10),(10,2),(6,8),(6,10),(8,9),(3,11),(3,4)]
def target : Array Nat := #[2081,2067,1668,8,56,32,192,128,324,964,1600,2056]
def step (a : Array Nat) (g : Nat × Nat) : Array Nat :=
  a.set! g.2 (a[g.2]! ^^^ a[g.1]!)
def run (a : Array Nat) (gs : List (Nat × Nat)) : Array Nat :=
  gs.foldl step a
theorem actual_coefficients : run base gates = target := by decide
theorem actual_reverse : run (run base gates) gates.reverse = base := by decide
theorem cx_involution (x y : Bool) : Bool.xor (Bool.xor y x) x = y := by
  cases x <;> cases y <;> decide
#print axioms actual_coefficients
#print axioms actual_reverse
#print axioms cx_involution
end ActualNormChart
