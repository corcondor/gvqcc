import Std
set_option warningAsError true
set_option maxRecDepth 20000
set_option maxHeartbeats 0
namespace GuardedCubic

def bx := Bool.xor
theorem shared_factor (a b c d : Bool) :
    bx (a && b && c) (a && b && d) = (a && b && bx c d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem affine_square (a b c : Bool) :
    bx (a && b && c) (a && b && bx a c) = (a && b) := by
  cases a <;> cases b <;> cases c <;> decide

theorem dirty_echo (d a b c : Bool) :
    bx (d && c) (bx d (a && b) && c) = (a && b && c) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

-- The homogeneous cubic contraction of l_a*l_b*l_c on coordinates i,j
-- lies in span(a,b,c). This scalar identity is evaluated at each output k.
theorem contract_det (ai aj ak bi bj bk ci cj ck : Bool) :
    bx (bx (bx (ai && bj && ck) (ai && bk && cj))
        (bx (aj && bi && ck) (aj && bk && ci)))
        (bx (ak && bi && cj) (ak && bj && ci)) =
      bx (bx ((bx (ai && bj) (aj && bi)) && ck)
        ((bx (ai && cj) (aj && ci)) && bk))
        ((bx (bi && cj) (bj && ci)) && ak) := by
  cases ai <;> cases aj <;> cases ak <;> cases bi <;> cases bj <;>
    cases bk <;> cases ci <;> cases cj <;> cases ck <;> decide

abbrev Term := Nat × Nat × Nat
def parity (xs : List Bool) : Bool := xs.foldl bx false
def lin (m x : Nat) : Bool :=
  parity ((List.range 7).map (fun i => m.testBit i && x.testBit i))
def mono (m x : Nat) : Bool := Nat.land m x == m
def phase (ts : List Term) (x : Nat) : Bool :=
  parity (ts.map (fun (a,b,c) => lin a x && lin b x && lin c x))
def extra (ms : List Nat) (x : Nat) : Bool := parity (ms.map (fun m => mono m x))
def agree (old new : List Term) (ms : List Nat) : Bool :=
  (List.range 128).all (fun x => phase old x == bx (phase new x) (extra ms x))

-- Coefficients of the homogeneous squarefree cubic, from a single term.
def coeff (t : Term) (i j k : Nat) : Bool :=
  let (a,b,c) := t
  parity [a.testBit i && b.testBit j && c.testBit k,
    a.testBit i && b.testBit k && c.testBit j,
    a.testBit j && b.testBit i && c.testBit k,
    a.testBit j && b.testBit k && c.testBit i,
    a.testBit k && b.testBit i && c.testBit j,
    a.testBit k && b.testBit j && c.testBit i]
def cv (ts : List Term) (i j : Nat) : Nat :=
  (List.range 7).foldl (fun v k =>
    if k == i || k == j then v
    else if parity (ts.map (fun t => coeff t i j k)) then v + 2^k else v) 0

-- Explicit span closure in the seven-coordinate chart (at most 128 elements).
def insertSpan (s : List Nat) (v : Nat) : List Nat :=
  if s.contains v then s else s ++ s.map (fun x => Nat.xor x v)
def contractSpan (ts : List Term) : List Nat :=
  ((List.range 7).flatMap (fun i =>
    ((List.range 7).filter (fun j => i < j)).map (fun j => cv ts i j))).foldl insertSpan [0]
def sizes (rows : List (List Term)) : List Nat := rows.map (fun ts => (contractSpan ts).length)
def observed : List (List (List Term)) := [
  [[(4,34,98),(58,41,2)],[(49,93,67),(54,116,87)],[(27,95,20),(115,65,125)],[(4,73,55),(81,92,40)],[(4,64,32)],[(4,64,32),(49,93,67),(54,116,87)],[(4,64,32),(58,11,32)]],
  [[(8,34,98),(51,37,2)],[(52,93,70),(58,120,94)],[(23,95,24),(118,68,125)],[(8,69,62),(84,89,33)],[(8,64,32)],[(8,64,32),(52,93,70),(58,120,94)],[(8,64,32),(51,7,32)]],
  [[(8,65,67),(113,37,64)],[(21,62,70),(89,27,94)],[(116,126,24),(87,6,63)],[(8,38,93),(22,58,33)],[(8,2,1)],[(8,2,1),(21,62,70),(89,27,94)],[(8,2,1),(113,100,1)]],
  [[(16,66,70),(106,97,2)],[(73,61,7),(90,92,31)],[(43,63,24),(79,5,125)],[(16,37,91),(13,60,96)],[(16,4,64)],[(16,4,64),(73,61,7),(90,92,31)],[(16,4,64),(106,35,64)]],
  [[(1,36,38),(60,104,4)],[(112,91,70),(53,51,87)],[(92,95,17),(118,66,123)],[(1,74,117),(82,27,40)],[(1,2,32)],[(1,2,32),(112,91,70),(53,51,87)],[(1,2,32),(60,76,32)]],
  [[(2,20,21),(116,44,16)],[(76,107,25),(86,71,91)],[(120,123,66),(93,9,111)],[(2,41,94),(73,99,36)],[(2,1,4)],[(2,1,4),(76,107,25),(86,71,91)],[(2,1,4),(116,56,4)]]
]
-- For patterns [9,48,68,130,256,304,1288], ranks [6,6,6,6,3,7,5].
-- Zero pattern omitted; its phase is identically zero.
theorem observed_rank_0 : sizes (observed[0]!) = [64,64,64,64,8,128,32] := by decide
theorem observed_rank_1 : sizes (observed[1]!) = [64,64,64,64,8,128,32] := by decide
theorem observed_rank_2 : sizes (observed[2]!) = [64,64,64,64,8,128,32] := by decide
theorem observed_rank_3 : sizes (observed[3]!) = [64,64,64,64,8,128,32] := by decide
theorem observed_rank_4 : sizes (observed[4]!) = [64,64,64,64,8,128,32] := by decide
theorem observed_rank_5 : sizes (observed[5]!) = [64,64,64,64,8,128,32] := by decide
theorem hypothetical_0 : agree [(4,64,32),(4,32,96),(56,43,2)] [(56,2,17)] [36] = true := by decide
theorem hypothetical_1 : agree [(8,64,32),(8,32,96),(49,39,2)] [(49,20,2)] [40] = true := by decide
theorem hypothetical_2 : agree [(8,2,1),(51,50,84),(102,85,84)] [(8,2,1)] [4,5,16,17,64,65] = true := by decide
theorem hypothetical_3 : agree [(16,4,64),(16,64,68),(104,99,2)] [(104,2,9)] [80] = true := by decide
theorem hypothetical_4 : agree [(1,2,32),(1,32,34),(56,108,4)] [(80,56,4)] [33] = true := by decide
theorem hypothetical_5 : agree [(2,1,4),(10,73,64),(75,65,9)] [(12,2,1)] [1,3,9,65,66] = true := by decide
theorem cost_floor (r n : Nat) (h : r ≤ 3*n) :
    (r+2)/3 ≤ n := by omega
#print axioms shared_factor
#print axioms affine_square
#print axioms dirty_echo
#print axioms contract_det
#print axioms observed_rank_0
#print axioms observed_rank_1
#print axioms observed_rank_2
#print axioms observed_rank_3
#print axioms observed_rank_4
#print axioms observed_rank_5
#print axioms hypothetical_0
#print axioms hypothetical_1
#print axioms hypothetical_2
#print axioms hypothetical_3
#print axioms hypothetical_4
#print axioms hypothetical_5
#print axioms cost_floor
end GuardedCubic
