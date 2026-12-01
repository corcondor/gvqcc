import Std
set_option autoImplicit false
set_option maxRecDepth 65536
set_option maxHeartbeats 0
namespace Q36cExterior
def bx (a b : Bool) : Bool := Bool.xor a b
def dot3 (m x : Nat) : Bool :=
  bx (bx (m.testBit 0 && x.testBit 0) (m.testBit 1 && x.testBit 1)) (m.testBit 2 && x.testBit 2)
def value (m c i x : Nat) : Bool := bx (dot3 m x) (c.testBit i)
def independent3 (a b c : Nat) : Bool :=
  a != 0 && b != 0 && c != 0 && a != b && b != c && c != a && (Nat.xor (Nat.xor a b) c != 0)
def independent2 (a b : Nat) : Bool := a != 0 && b != 0 && a != b
def parity (l : List Bool) : Bool := l.foldl bx false
def cubicDelta (a b c k x : Nat) : Bool :=
  bx (value a k 0 x && value b k 1 x && value c k 2 x) (x == 7)
def quadraticDelta (a b k x : Nat) : Bool :=
  bx (value a k 0 x && value b k 1 x) (x == 3)
-- A finite GL(3,2) affine-chart check of the top ANF coefficient.
def chart3Certificate : Bool :=
  (List.range 8).all fun a => (List.range 8).all fun b => (List.range 8).all fun c =>
    (List.range 8).all fun k =>
      if independent3 a b c then !(parity ((List.range 8).map (cubicDelta a b c k))) else true
theorem chart3_degree_drop : chart3Certificate = true := by decide
def chart2Certificate : Bool :=
  (List.range 4).all fun a => (List.range 4).all fun b => (List.range 4).all fun k =>
    if independent2 a b then !(parity ((List.range 4).map (quadraticDelta a b k))) else true
theorem chart2_degree_drop : chart2Certificate = true := by decide
theorem guard_chart_repayment (g h p l : Bool) :
    bx (g && bx p l) (h && p) = bx (g && l) (bx g h && p) := by
  cases g <;> cases h <;> cases p <;> cases l <;> decide
theorem affine_control_data (g t p l : Bool) :
    bx (bx t (g && bx p l)) (g && p) = bx t (g && l) := by
  cases g <;> cases t <;> cases p <;> cases l <;> decide
#print axioms chart3_degree_drop
#print axioms chart2_degree_drop
#print axioms guard_chart_repayment
#print axioms affine_control_data
end Q36cExterior
