import Std
namespace GVQCC.Exp057Moments

def xsum : List Bool → Bool
  | [] => false
  | x :: xs => Bool.xor x (xsum xs)

theorem distribute (a b c : Bool) :
    Bool.xor (a && b) (a && c) = (a && Bool.xor b c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem factorList (a : Bool) (l : List Bool) :
    xsum (l.map (fun b => a && b)) = (a && xsum l) := by
  induction l with
  | nil => cases a <;> rfl
  | cons b bs ih =>
    simp only [List.map_cons, xsum, ih]
    exact distribute a b (xsum bs)

theorem dirtyUndo (t a b : Bool) :
    Bool.xor (Bool.xor t (a && b)) (a && b) = t := by
  cases t <;> cases a <;> cases b <;> decide

def step (a : Nat) : Nat :=
  let b := 2*a
  if b ≥ 4096 then Nat.xor b 4179 else b

def mulLoop : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b =>
    Nat.xor (if b % 2 = 1 then a else 0) (mulLoop n (step a) (b/2))

def gfMul (a b : Nat) := mulLoop 12 a b
def node (p : Nat) := gfMul (gfMul p (Nat.xor p 1)) (gfMul (Nat.xor p 2) (Nat.xor p 3))
def scales : List Nat :=
  [1,1,1,1,22,22,22,22,23,23,23,23,380,380,380,380,381,381,381,381,
   362,362,362,362,363,363,363,363,2027,2027,2027,2027,2026,2026,2026,2026,
   2045,2045,2045,2045,2044,2044,2044,2044,1687,1687,1687,1687,
   1686,1686,1686,1686,1665,1665,1665,1665,1664,1664,1664,1664,
   3833,3833,3833,3833,3832,3832]
def xsumN : List Nat → Nat
  | [] => 0
  | x::xs => Nat.xor x (xsumN xs)

set_option maxRecDepth 10000 in
set_option maxHeartbeats 0 in
theorem concreteScales :
    ((List.range 66).all (fun i =>
      ((scales[i]!) != 0) && (gfMul (scales[i]!) (node 4) == node (i+4)))) = true := by
  decide

theorem scaleCancellation : xsumN scales = 0 := by decide
theorem deltaCancellation :
    xsumN ((List.range 66).map (fun i => Nat.xor (i+4) 4)) = 1 := by decide

end GVQCC.Exp057Moments
#print axioms GVQCC.Exp057Moments.distribute
#print axioms GVQCC.Exp057Moments.factorList
#print axioms GVQCC.Exp057Moments.dirtyUndo
#print axioms GVQCC.Exp057Moments.concreteScales
#print axioms GVQCC.Exp057Moments.scaleCancellation
#print axioms GVQCC.Exp057Moments.deltaCancellation
