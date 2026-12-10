import Std

namespace DQI.ClassMoments

def mul8 (a b : Nat) : Nat := Id.run do
  let mut x := a
  let mut out := 0
  for i in [0:3] do
    if b.testBit i then out := out ^^^ x
    x := if x.testBit 2 then (x <<< 1) ^^^ 11 else x <<< 1
  return out

def points : List Nat := [1, 2, 4, 3, 6, 7, 5]

def weight (s : Nat) : Nat := ((List.range 7).filter s.testBit).length

def label (s : Nat) : Nat := Id.run do
  let mut key := 0
  for i in [0:7] do
    if s.testBit i then
      let x := points[i]!
      key := key ^^^ (x + 8 * mul8 (mul8 x x) x)
  return key

def masks : List Nat := List.range 128

theorem smallClassLabels :
    ((masks.filter fun s => weight s ≤ 3).map label).mergeSort (· ≤ ·) = List.range 64 := by
  native_decide

theorem complementRetainsLabel :
    (masks.all fun s => label (s ^^^ 127) == label s) = true := by
  native_decide

theorem copyOneBitToCompleteTheBasis :
    (masks.map fun s => label s + 64 * (if s.testBit 6 then 1 else 0)).mergeSort (· ≤ ·) = masks := by
  native_decide

def majority (a b c : Bool) : Bool := a ^^ ((a ^^ b) && (a ^^ c))

def overflow (s : Nat) : Bool :=
  let left := majority (s.testBit 0) (s.testBit 1) (s.testBit 2)
  let right := majority (s.testBit 3) (s.testBit 4) (s.testBit 5)
  let a := s.testBit 0 ^^ s.testBit 1 ^^ s.testBit 2
  let b := s.testBit 3 ^^ s.testBit 4 ^^ s.testBit 5
  majority left right (majority a b (s.testBit 6))

theorem overflowIsWeightAtLeastFour :
    (masks.all fun s => overflow s == decide (4 ≤ weight s)) = true := by
  native_decide

theorem chooseSmallSide :
    (masks.all fun s => decide (weight (if overflow s then s ^^^ 127 else s) ≤ 3)) = true := by
  native_decide

theorem complementPhase (support total : Bool) :
    (total ^^ (total ^^ support)) = support := by
  cases support <;> cases total <;> decide

end DQI.ClassMoments
