import Std
set_option autoImplicit false
set_option maxRecDepth 8192
set_option maxHeartbeats 0
namespace DegreeShear
def bx (a b : Bool) : Bool := Bool.xor a b
def dot2 (m x : Bool × Bool) : Bool :=
  bx (m.1 && x.1) (m.2 && x.2)
def cx (x : Bool × Bool) : Bool × Bool := (x.1,bx x.1 x.2)
def dualCx (m : Bool × Bool) : Bool × Bool := (bx m.1 m.2,m.2)
theorem transpose_cx (a b u v : Bool) :
    dot2 (a,b) (cx (u,v)) = dot2 (dualCx (a,b)) (u,v) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide
theorem measured_product (a b m z : Bool) :
    (m && bx z (a && b)) = bx (m && z) (m && a && b) := by
  cases a <;> cases b <;> cases m <;> cases z <;> decide
theorem measured_clean_product (a b m : Bool) :
    bx (m && (a && b)) (m && a && b) = false := by
  cases a <;> cases b <;> cases m <;> decide
theorem phase_cancel (p u : Bool) : bx (bx p u) u = p := by
  cases p <;> cases u <;> decide
theorem clear_target_required :
    bx (true && bx true (false && false)) (true && false && false) = true := by decide
theorem block_order {L H : Type} (f : L → L) (g : H → H)
    (cross : L → H → H) (l : L) (h : H) :
    (let h' := g h; let h'' := cross l h'; (f l,h'')) =
    (f l, cross l (g h)) := rfl

-- Finite basis-pair certificate for the actual PR394 rank-42 field tensor.
def xtime (a : Nat) : Nat :=
  if 2*a < 4096 then 2*a else Nat.xor (2*a) 4179
def mulAux : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b => Nat.xor (if b%2 == 1 then a else 0) (mulAux n (xtime a) (b/2))
def gf (a b : Nat) : Nat := mulAux 12 a b
def terms : List (Nat × Nat) :=
  [(16,285),(2636,66),(2652,351),(3871,3465),(3892,362),(43,3299),(3519,1680),(2758,1085),(1913,685),(1071,140),(396,142),(1443,2),(3061,1468),(1256,1537),(3869,957),(417,2327),(2046,2155),(1631,380),(459,1044),(464,2075),(27,3087),(527,445),(2444,2852),(2947,2713),(1381,379),(3598,2951),(2923,3017),(1790,2245),(3324,309),(2562,834),(923,2494),(754,2738),(361,2187),(935,3114),(3246,778),(3849,1096),(308,3466),(2318,2920),(2106,3712),(659,416),(1440,2146),(1843,2760)]
def tensorBasis (i j : Nat) : Nat :=
  terms.foldl (fun acc t =>
    if ((t.1 / 2^i)%2 == 1) && ((t.1 / 2^j)%2 == 1) then Nat.xor acc t.2 else acc) 0
def cert : Bool :=
  (List.range 12).all (fun i => (List.range 12).all
    (fun j => tensorBasis i j == gf (2^i) (2^j)))
theorem tensor42_basis : cert = true := by decide
theorem tensor_length : terms.length = 42 := by decide
theorem packed17_saved : (480994-431790 : Nat) = 49204 := by decide
theorem adjoint_paid : (2856-1428 : Nat) = 1428 := by decide
#print axioms transpose_cx
#print axioms measured_product
#print axioms measured_clean_product
#print axioms phase_cancel
#print axioms clear_target_required
#print axioms block_order
#print axioms tensor42_basis
#print axioms tensor_length
#print axioms packed17_saved
#print axioms adjoint_paid
end DegreeShear
