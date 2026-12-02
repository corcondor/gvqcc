import Std
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace WavefrontFusion
def add (a b : Bool) := Bool.xor a b
-- For row shear B(a,b)=(a,b+a), transpose maps (u,v) to (u+v,v).
theorem hmr_shear (a b u v : Bool) :
  add (a && u) (add b a && v) = add (a && add u v) (b && v) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

theorem paired_action (p q a b w v : Bool) :
  let r := add (a && p) (w && q)
  let s := add (b && r) (v && p)
  s = add ((add (a && b) v) && p) ((b && w) && q) := by
  cases p <;> cases q <;> cases a <;> cases b <;> cases w <;> cases v <;> decide

-- Rank of the actual five HMR coordinate changes. Rows are binary masks.
def changes : List (List Nat) := [[5974061,1358832,9218691,3706310,14312584,15426865,11184863,9798679,11482365,2988158,9907452,2452845,14286239,11254459,2396745,15003214,9627950,12090247,479349,13958479,14741006,11172519,5825934,15974203],[2649999,14806372,8040630,10147154,15770453,11058664,1863618,14860331,13127352,13586421,4110676,6537272,13671689,3646330,7460637,13630719,12975199,7747427,14700036,14712327,2343484,3150593,11270847,6309380],[16523606,16685126,15283059,1367942,9845542,9731522,15522238,2862267,7711501,11137914,10491677,14486783,15290004,8058799,14552544,15515339,2380357,4740229,7812979,14687745,12942423,10377701,13749532,1241391],[10967920,13597635,16582577,7344129,1367405,6953005,3250349,9656813,4416410,15621950,237519,10038525,1069317,7554868,8788065,7341824,12717088,15257228,12274612,884952,8046508,1946075,16740342,5698927],[445499,9129222,13084803,9659653,8788877,7342410,13930978,415332,278298,2283399,8458083,14688259,12942423,5973426,5215481,12794931,4113388,14986826,13286571,6297089,16097113,5940650,7812979,14687745]]
def binaryRank (rows : List Nat) : Nat :=
  ((List.range 24).foldl (fun (s : Nat × List Nat) j =>
    match s.2.find? (fun x => Nat.testBit x j) with
    | none => s
    | some p =>
      (s.1 + 1, (s.2.map (fun x => if Nat.testBit x j then Nat.xor x p else x)).filter (· != 0))) (0, rows)).1
theorem actual_hmr_invertibility : changes.all (fun c => binaryRank c == 24) = true := by decide

-- Actual terminal-10 nonconstant monomial coefficients, normalized continuants.
def gmul : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b =>
    Nat.xor (if b % 2 = 1 then a else 0)
      (gmul n (if a < 2048 then a * 2 else Nat.xor (a * 2) 4179) (b / 2))
def mulF (a b : Nat) : Nat := if a == 0 || b == 0 then 0 else gmul 12 a b
def conv (w a : List Nat) (n : Nat) : List Nat :=
  (List.range n).map (fun i => (List.range w.length).foldl (fun z j =>
    if j <= i then Nat.xor z (mulF (w.getD j 0) (a.getD (i-j) 0)) else z) 0)
def step (k : Nat) (v w : List Nat) (d : Nat) : List Nat :=
  let a := v.take (k+1)
  let b := (v.drop (k+1)).take k
  let c := (v.drop (2*k+1)).take k
  let e := v.drop (3*k+1)
  if d == 0 then conv w c (k+2) ++ conv w e (k+1) ++ a ++ b
  else if d == 1 then a ++ [0] ++ b ++ [0] ++ List.replicate (2*k+1) 0
  else [0] ++ a ++ [0] ++ b ++ List.replicate (2*k+1) 0
def weights : List (List Nat) := [[1421,632,1421],[3536,1997,3536],[1463,1235,1463],[3772,3676,3772],[1971,1010,1971],[2974,1404,2974],[3350,2036,3350],[334,3303,334],[2819,792,2819]]
def paths : List (List Nat) := [[1,0,0,0,0,0,0,0,0,0],[1,0,0,0,0,0,0,0,0,1],[1,0,0,0,0,0,0,0,0,2],[1,0,0,0,0,0,0,1,1,0],[1,0,0,0,0,0,0,1,1,1],[1,0,0,0,0,0,0,1,1,2],[1,0,0,0,0,0,0,1,2,0],[1,0,0,0,0,1,1,0,0,0],[1,0,0,0,0,1,1,0,0,1],[1,0,0,0,0,1,1,0,0,2],[1,0,0,0,0,1,1,1,1,0],[1,0,0,1,1,0,0,0,0,0],[1,0,0,1,1,0,0,0,0,1],[1,0,0,1,1,0,0,0,0,2],[1,0,0,1,1,0,0,1,1,0],[1,1,1,0,0,0,0,0,0,0],[1,1,1,0,0,0,0,0,0,1],[1,1,1,0,0,0,0,0,0,2],[1,1,1,0,0,0,0,1,1,0],[2,0,0,0,0,0,0,0,0,0],[2,0,0,0,0,0,0,0,0,2],[0,1,0,0,0,0,0,0,0,0],[0,1,0,0,0,0,0,0,1,0],[0,1,0,0,0,0,0,0,1,1],[0,1,0,0,0,0,0,0,1,2],[0,1,0,0,0,0,0,0,2,0],[0,1,0,0,0,0,1,0,0,0],[0,1,0,0,0,0,1,0,0,1],[0,1,0,0,0,0,1,0,0,2],[0,1,0,0,0,0,1,1,1,0],[0,1,0,0,1,0,0,0,0,0],[0,1,0,0,1,0,0,0,0,1],[0,1,0,0,1,0,0,0,0,2],[0,1,0,0,1,0,0,1,1,0],[0,1,1,0,0,0,0,0,0,0],[0,1,1,0,0,0,0,0,0,1],[0,1,1,0,0,0,0,0,0,2],[0,1,1,0,0,0,0,1,1,0],[0,2,0,0,0,0,0,0,0,0],[0,2,0,0,0,0,0,0,2,0]]
def monomial (p : List Nat) : List Nat :=
  let initial := if p.headD 0 == 0 then [0,0,1,1] else if p.headD 0 == 1 then [1,0,0,0] else [0,1,0,0]
  ((weights.zip (p.drop 1)).foldl (fun (s : Nat × List Nat) (w,d) => (s.1+1, step s.1 s.2 w d)) (1, initial)).2
def pivots : List (Nat × Nat) := [(29,924),(8,924),(9,924),(27,18),(6,18),(7,18),(28,18),(26,3308),(5,3308),(4,3308),(25,3298),(24,350),(3,350),(2,812),(23,380),(22,3613),(1,3613),(0,1545),(21,1871),(30,924),(10,924),(19,1668),(37,374),(17,374),(18,374),(38,374),(36,1081),(16,1081),(15,1081),(35,3249),(34,976),(14,976),(13,2772),(33,2755),(32,3613),(12,3613),(11,1545),(31,1871),(20,1668),(39,374)]
def reduceRow (v : List Nat) (b : List (Nat × List Nat)) : List Nat :=
  b.foldl (fun r (j,row) =>
    let a := r.getD j 0
    if a == 0 then r else List.zipWith (fun x y => Nat.xor x (mulF a y)) r row) v
def checkElim : List (List Nat × (Nat × Nat)) → List (Nat × List Nat) → Bool
  | [], _ => true
  | (v,(p,iv)) :: rest, b =>
    let r := reduceRow v b
    (r.length == 40) && (p < 40) && !(b.any (fun x => x.1 == p)) &&
      (mulF (r.getD p 0) iv == 1) &&
      checkElim rest (b ++ [(p,r.map (mulF iv))])
theorem terminal10_affine_span_certificate :
  paths.length = 40 ∧ pivots.length = 40 ∧
  checkElim ((paths.map monomial).zip pivots) [] = true := by decide

theorem resource :
  564 + 240 + 49 + 47 = 900 ∧
  564 + 49 + 480 = 1093 ∧
  47 - 24 + 12 - 24 = 11 ∧
  11 + 12 + 24 = 47 ∧
  (25+26+27+28+29+30+31+32+33+34)*42 = 12390 := by decide

#print axioms hmr_shear
#print axioms paired_action
#print axioms actual_hmr_invertibility
#print axioms terminal10_affine_span_certificate
#print axioms resource
end WavefrontFusion
