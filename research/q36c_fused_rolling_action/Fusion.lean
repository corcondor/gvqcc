import Std
set_option autoImplicit false
set_option maxHeartbeats 0
namespace FusedRollingAction
-- Generic algebraic action of two consecutive continuant matrices.
theorem pairAction {R : Type} (add mul : R → R → R)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (dist : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (a b w v p q : R) :
    add (mul b (add (mul a p) (mul w q))) (mul v p) =
      add (add (mul (mul b a) p) (mul (mul b w) q)) (mul v p) := by
  rw [dist b (mul a p) (mul w q), assoc b a p, assoc b w q]

def x (a b : Bool) : Bool := Bool.xor a b
def m (a b : Bool) : Bool := a && b
theorem sumOnly (a b a' b' p q : Bool) (h : x a b = x a' b') :
    x (m (x a b) p) q = x (m (x a' b') p) q := by rw [h]

theorem measuredBasis (a b s t : Bool) :
    x (m s a) (m t (x a b)) = x (m (x s t) a) (m t b) := by
  cases a <;> cases b <;> cases s <;> cases t <;> decide

-- The CRT obstruction: in a field, for any nonzero linear observable,
-- no nonzero multiplicand direction is invisible for every second input.
-- Only the multiplicative field axioms needed here are supplied explicitly.
theorem residueObservable {K : Type} (mul : K → K → K) (inv : K → K)
    (zero one : K)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (leftUnit : ∀ a, mul one a = a)
    (rightInv : ∀ a, a ≠ zero → mul a (inv a) = one)
    (obs : K → Bool) (u a : K) (hu : obs u = true) (ha : a ≠ zero) :
    ∃ p : K, obs (mul a p) = true := by
  refine ⟨mul (inv a) u, ?_⟩
  rw [← assoc, rightInv a ha, leftUnit, hu]

def reduceColumn (z : Nat) (ps : List (Nat × Nat)) : Nat :=
  ps.foldl (fun s r => if Nat.testBit s r.1 then Nat.xor s r.2 else s) z
def insertPivot (p : Nat × Nat) : List (Nat × Nat) → List (Nat × Nat)
  | [] => [p]
  | q::qs => if p.1 > q.1 then p::q::qs else q::insertPivot p qs
def rankCalc (cs : List Nat) : Nat :=
  (cs.foldl (fun ps c => let r := reduceColumn c ps
    if r == 0 then ps else insertPivot (Nat.log2 r, r) ps) []).length
-- Masks extracted from the original physical interval. A0 followed by A1.
def originalFirst : List (List Nat) :=
  [[238,1245,275,2508,2781,2664,264,2900,2120,2094,2846,3634],
   [1557,914,3594,1585,3161,2986,420,882,4034,3522,926,3284],
   [1210,1146,1692,1245,275,3480,2708,3456,2416,4042,342,2112],
   [641,1449,2530,2611,3765,628,770,3286,304,2928,406,3612],
   [46,577,372,2271,1023,1094,2098,548,1922,2424,862,2696],
   [1245,1486,2097,785,91,2958,2738,796,102,816,1324,3804],
   [1650,550,167,509,3345,3516,386,3566,1748,312,2020,2632],
   [73,1013,4057,3859,695,592,2068,3256,3732,1410,1828,3092],
   [742,1053,1871,3583,4093,1122,804,586,2086,1930,1516,2176],
   [3165,4008,3116,3294,3492,3315,1616,2232,556,2838,678,2864]]
def originalRows (r : List Nat) : List Nat := r ++ r.map (fun z => Nat.xor z (4096*z))
def eye : List Nat := (List.range 12).map (fun i => 2^i)
def sumRows : List Nat := eye.map (fun z => Nat.xor z (4096*z))
def latestTail : List (List Nat) :=
  [[2310300,987067,14715118,3535358,15921271,8082122,2793358,13562089,2484082,13283546,5558787,10957284],
   [4866204,10203067,6220014,6451710,12165239,9093834,4628366,1970409,12650354,16064730,16630275,844260],
   [282780,11476923,501998,8524286,12464247,11604682,3813262,10662121,1329010,2027738,7442947,13140452],
   [6103196,11960251,15337710,3568126,1863799,16364234,11714446,11497705,6440818,10080474,16740867,11801060],
   [8245404,2322363,2058478,10506750,16617591,16659146,5259150,14262505,1136498,4243674,2642435,10088932],
   [16601244,343995,13154542,2228734,14553207,16130762,13352846,1601769,563058,10199258,9372163,12927460],
   [12128412,2031547,14055662,11940350,10281079,15037130,7655310,4477161,1120114,9212122,336387,8593892],
   [401564,14643131,7796974,9703934,794743,13619914,15708046,7180521,2049906,16117978,6373891,9204196]]
def latestRows : List (List Nat) :=
  (originalFirst.take 2).map originalRows ++ latestTail.map (fun r => eye ++ r)
theorem originalRank : originalFirst.all (fun r => rankCalc (originalRows r) == 24) = true := by decide
theorem originalSumChart : originalFirst.all (fun r =>
    rankCalc ((originalRows r).drop 12 ++ sumRows) == 12) = true := by decide
theorem latestRank : latestRows.all (fun r => rankCalc r == 24) = true := by decide
theorem latestEarlyChart :
    (latestRows.take 2).all (fun r => rankCalc (r.drop 12 ++ sumRows) == 12) = true := by decide
theorem latestOtherChart :
    latestTail.all (fun r => rankCalc (r ++ sumRows) > 12) = true := by decide
theorem width : (564 + 240 + 49 + 36 : Nat) = 889 ∧ 900 - 889 = 11 ∧ 853 + 48 = 901 := by decide
theorem cost : (2142+2310+2478+2646+2814 : Nat) = 12390 ∧
    709938-697704 = 12234 ∧ 472590360-12234 = 472578126 := by decide
#print axioms pairAction
#print axioms sumOnly
#print axioms measuredBasis
#print axioms residueObservable
#print axioms originalRank
#print axioms originalSumChart
#print axioms latestRank
#print axioms latestEarlyChart
#print axioms latestOtherChart
#print axioms width
#print axioms cost
end FusedRollingAction
