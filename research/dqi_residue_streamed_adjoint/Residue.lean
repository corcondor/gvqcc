import Std

set_option maxRecDepth 100000
set_option maxHeartbeats 0

namespace StreamResidue

def parity (x : Nat) : Bool :=
  (List.range 12).foldl (fun s i => s ^^ x.testBit i) false

def mul (a b : Nat) : Nat :=
  ((List.range 12).foldl (fun (r,x) i =>
    let y := x <<< 1
    (if b.testBit i then r ^^^ x else r,
      if y.testBit 12 then y ^^^ 0x1053 else y)) (0,a)).1

def pow (a n : Nat) : Nat :=
  (List.range n).foldl (fun x _ => mul x a) 1

def b6 : List Nat := [1,936,1199,70,130,1511]
def b3 : List Nat := [1,936,1199]

def coord (bs : List Nat) (x : Nat) : Nat :=
  ((bs.zipIdx).foldl (fun s (b,i) => if x.testBit i then s ^^^ b else s) 0)

def terms : List (Nat × Nat × Nat) :=
  [(1,1,36),(8,8,4),(9,9,32),(7,7,27),(56,56,3),(63,63,24),
   (53,53,57),(30,30,55),(43,43,14),(51,51,15),(46,46,49),
   (29,29,62),(4,4,45),(32,32,5),(36,36,40)]

def tensor (a b : Nat) : Nat :=
  terms.foldl (fun s (l,r,c) =>
    if parity (a &&& l) && parity (b &&& r) then s ^^^ c else s) 0

theorem rank15Basis :
    (List.range 6).all (fun i =>
      (List.range 6).all (fun j =>
        coord b6 (tensor (1 <<< i) (1 <<< j)) ==
        mul (coord b6 (1 <<< i)) (coord b6 (1 <<< j)))) = true := by decide

def swap (x a b : Nat) : Nat := if x == a then b else if x == b then a else x

def logPlan (x : Nat) : Nat := (swap (swap x 0 6) 2 7) ^^^ 1

theorem logTable :
    (List.range 8).map logPlan = [7,0,6,2,5,4,1,3] := by decide

def shear (x : Nat) (uv : Nat × Nat) : Nat :=
  if parity (x &&& uv.2) then x ^^^ uv.1 else x

def scalePaths : List (List (Nat × Nat)) :=
  [[(1,4),(3,7),(5,5)],[(1,2),(3,7),(6,6)],[(1,2),(2,4),(6,7)]]

def scale (x log : Nat) : Nat :=
  scalePaths.zipIdx.foldl (fun t (path,i) =>
    if log.testBit i then path.foldl shear t else t) x

theorem cyclicScale :
    (List.range 8).all (fun e =>
      (List.range 8).all (fun x =>
        coord b3 (scale x e) == mul (coord b3 x) (pow 936 e))) = true := by decide

def norm3 (v : Nat) : Nat :=
  let z := mul (coord b6 v) (pow (coord b6 v) 8)
  ((List.range 8).find? (fun x => coord b3 x == z)).getD 8

def inverse6 (v : Nat) : Nat :=
  let x := v &&& 7
  let y := v >>> 3
  let e := logPlan (norm3 v)
  (scale (x ^^^ y) e) ||| (scale y e <<< 3)

theorem inverse6All :
    (List.range 64).all (fun v =>
      norm3 v < 8 &&
      (if v == 0 then inverse6 v == 0
       else mul (coord b6 v) (coord b6 (inverse6 v)) == 1)) = true := by decide

theorem pullback (a b c m : Bool) :
    (m && (a ^^ b ^^ c)) = ((m && a) ^^ (m && b) ^^ (m && c)) := by
  cases a <;> cases b <;> cases c <;> cases m <;> rfl

theorem root_share (f r a b c d : Bool) :
    ((f && r && a && b) ^^ (f && r && c && d)) =
    (f && r && ((a && b) ^^ (c && d))) := by
  cases f <;> cases r <;> cases a <;> cases b <;> cases c <;> cases d <;> rfl

theorem repay (coin f r : Bool) :
    (coin && (f && r)) ^^ (coin && f && r) = false := by
  cases coin <;> cases f <;> cases r <;> rfl

theorem pivot2 (a b : Bool) :
    let p := a
    let q := (!a && b)
    (p || q) = (a || b) ∧ (p && q) = false := by
  cases a <;> cases b <;> decide

theorem width_costs :
    25 + 21 = 46 ∧ 25 + 18 = 43 ∧ 25 + 10 = 35 ∧
    3*15 + 3*6 + 3 + 3 = 69 ∧
    15 + 6 + 2*(2+18) + 3*15 = 106 := by decide

#print axioms rank15Basis
#print axioms logTable
#print axioms cyclicScale
#print axioms inverse6All
#print axioms pullback
#print axioms root_share
#print axioms repay
#print axioms pivot2
#print axioms width_costs

end StreamResidue
