import Std.Tactic.BVDecide
set_option maxRecDepth 10000
set_option maxHeartbeats 0
set_option autoImplicit false
namespace InvSqrtPhaseCube
def bx (a b : Bool) : Bool := Bool.xor a b
def bnat (a : Bool) : Nat := if a then 1 else 0

-- Contract extracted from the four-product terminal macro of the
-- 36Q f5d4cad3... parent. Only surviving coordinates q16..21,q22,q23
-- and the retired q24 are represented here.
def state (w : Nat) : Nat × Bool :=
  let a := w.testBit 0
  let b := w.testBit 1
  let c := w.testBit 2
  let d := w.testBit 3
  let e := w.testBit 4
  let f := w.testBit 5
  let p1 := (bx (bx true b) f) && (bx a f)
  let p2 := (bx (bx (bx true a) c) p1) && (bx (bx true c) f)
  let p3 := d && (bx (bx (bx (bx (bx (bx true a) c) d) f) p1) p2)
  let p4 := (bx (bx (bx (bx (bx (bx (bx true a) c) e) f) p1) p2) p3) && f
  let y0 := bx (bx true a) f
  let y1 := bx a b
  let y2 := bx (bx (bx true a) c) p1
  let y3 := bx (bx y2 d) p2
  let y4 := bx (bx (bx (bx (bx (bx a c) e) f) p1) p2) p3
  let y5 := bx (bx true f) p4
  (bnat y0 + 2 * bnat y1 + 4 * bnat y2 + 8 * bnat y3 +
    16 * bnat y4 + 32 * bnat y5 + 64 * bnat p1 + 128 * bnat p2, p3)

theorem actual_cube :
    ([40, 7, 31, 23, 37, 10, 2, 26] : List Nat).map state =
      [(36, true), (44, false), (52, false), (60, false),
       (167, false), (175, true), (183, false), (191, true)] := by decide

-- 8 input words are present in the pinned local reachability mask.
theorem care_cube :
    ([40, 7, 31, 23, 37, 10, 2, 26] : List Nat).all
      (fun w => (0xfffe1fffff8007ff : Nat).testBit w) = true := by decide

-- Mod 8 phase polynomial on the affine cube. c_s is the aggregated
-- coefficient of the parity with nonzero mask s; c0 is a constant.
-- The eight equations are the target HMR-debt sign on that cube.
theorem seven_odd_coefficients
    (c0 c1 c2 c3 c4 c5 c6 c7 : BitVec 3)
    (h0 : c0 = 4)
    (h1 : c0+c1+c3+c5+c7 = 0)
    (h2 : c0+c2+c3+c6+c7 = 0)
    (h3 : c0+c1+c2+c5+c6 = 0)
    (h4 : c0+c4+c5+c6+c7 = 0)
    (h5 : c0+c1+c3+c4+c6 = 4)
    (h6 : c0+c2+c3+c4+c5 = 0)
    (h7 : c0+c1+c2+c4+c7 = 4) :
    (c1 &&& 1) = 1 ∧ (c2 &&& 1) = 1 ∧ (c3 &&& 1) = 1 ∧
    (c4 &&& 1) = 1 ∧ (c5 &&& 1) = 1 ∧ (c6 &&& 1) = 1 ∧
    (c7 &&& 1) = 1 := by bv_decide

#print axioms actual_cube
#print axioms care_cube
#print axioms seven_odd_coefficients
end InvSqrtPhaseCube
