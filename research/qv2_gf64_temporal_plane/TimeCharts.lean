import Std
namespace TemporalPlane
def f1 (a b c : Bool) : Bool := Bool.xor (Bool.xor (Bool.xor a b) c) (b && c)
def f2 (a b c : Bool) : Bool := Bool.xor (a && b) c
def f3 (a b c : Bool) : Bool := Bool.xor (Bool.xor b c) (a && c)
theorem shared (a b c : Bool) :
    Bool.xor (f2 a b c) (f3 a b c) =
      Bool.xor b (a && Bool.xor b c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem transition12 (a b c : Bool) :
    Bool.xor (f1 a b c)
      (Bool.xor (Bool.xor a b) (b && Bool.xor a c)) = f2 a b c := by
  cases a <;> cases b <;> cases c <;> decide
theorem transition23 (a b c : Bool) :
    Bool.xor (f2 a b c) (f1 a b c) =
      Bool.xor (f1 a b c) (f2 a b c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem measurementDebt (phase coin value : Bool) :
    Bool.xor (Bool.xor phase (coin && value)) (coin && value) = phase := by
  cases phase <;> cases coin <;> cases value <;> decide
def pairs : List (Nat × Nat) := [(0,1),(4,6),(2,4),(5,6),(0,3),(3,5),(1,7),(2,4),(0,3),(6,7)]
def planes : List (List Nat) := [[0,1,2,3],[0,1,4,5],[0,1,6,7],[0,2,4,6],[0,2,5,7],[0,3,4,7],[0,3,5,6]]
def fits (p : List Nat) (ab : Nat × Nat) : Bool := p.contains ab.1 && p.contains ab.2
theorem three_cover : pairs.all (fun ab => [[0,1,6,7],[0,2,4,6],[0,3,5,6]].any (fun p => fits p ab)) = true := by decide
theorem no_two_cover : planes.all (fun p => planes.all (fun q => !(pairs.all (fun ab => fits p ab || fits q ab)))) = true := by decide
theorem resource_count : 6+6+3+2=17 ∧ 6+4+10=20 := by decide
#print axioms shared
#print axioms transition12
#print axioms transition23
#print axioms measurementDebt
#print axioms three_cover
#print axioms no_two_cover
#print axioms resource_count
end TemporalPlane
