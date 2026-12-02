from crt42 import all_schemes
print("""import Std
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace PhysicalCRT
def gmul : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b =>
    Nat.xor (if b % 2 = 1 then a else 0)
      (gmul n (if a < 2048 then a * 2 else Nat.xor (a * 2) 4179) (b / 2))
def bitAt (x i : Nat) : Bool := ((x / (2^i)) % 2 == 1)
def coeff (t : List (Nat × Nat × Nat)) (i j : Nat) : Nat :=
  t.foldl (fun s (a,b,c) => if bitAt a i && bitAt b j then Nat.xor s c else s) 0
def checked (t : List (Nat × Nat × Nat)) : Bool :=
  (t.length == 42) &&
  (List.range 12).all (fun i => (List.range 12).all
    (fun j => coeff t i j == gmul 12 (2^i) (2^j)))
theorem distribute (a b c : Bool) :
    (a && Bool.xor b c) = Bool.xor (a && b) (a && c) := by
  cases a <;> cases b <;> cases c <;> decide
theorem commuteUpdates (x p q : Bool) :
    Bool.xor (Bool.xor x p) q = Bool.xor (Bool.xor x q) p := by
  cases x <;> cases p <;> cases q <;> decide
theorem dirtyFanout (t u a b : Bool) :
    Bool.xor (Bool.xor u t) (Bool.xor t (a && b)) = Bool.xor u (a && b) := by
  cases t <;> cases u <;> cases a <;> cases b <;> decide
theorem unchangedHMRPhase (v w m : Bool) (h : v = w) :
    (v && m) = (w && m) := by rw [h]
#print axioms distribute
#print axioms commuteUpdates
#print axioms dirtyFanout
#print axioms unchangedHMRPhase
""")
for i,(_,scheme) in enumerate(all_schemes()):
 print(f"def s{i} : List (Nat × Nat × Nat) := [" + ",".join(f"({a},{b},{c})" for a,b,c in scheme) + "]")
 print(f"theorem cert{i} : checked s{i} = true := by decide")
 print(f"#print axioms cert{i}")
print("end PhysicalCRT")
