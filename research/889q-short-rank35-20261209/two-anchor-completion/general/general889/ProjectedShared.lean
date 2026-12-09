-- SPDX-License-Identifier: Apache-2.0
prelude
import ProjectedPhase

namespace TwoAnchorCompletion

theorem combineSharedControl (a b c target : Bool) :
    Eq (bitXor (bitXor target (Bool.and a b)) (Bool.and a c))
       (bitXor target (Bool.and a (bitXor b c))) :=
  match a, b, c, target with
  | .false, .false, .false, .false => rfl
  | .false, .false, .false, .true => rfl
  | .false, .false, .true, .false => rfl
  | .false, .false, .true, .true => rfl
  | .false, .true, .false, .false => rfl
  | .false, .true, .false, .true => rfl
  | .false, .true, .true, .false => rfl
  | .false, .true, .true, .true => rfl
  | .true, .false, .false, .false => rfl
  | .true, .false, .false, .true => rfl
  | .true, .false, .true, .false => rfl
  | .true, .false, .true, .true => rfl
  | .true, .true, .false, .false => rfl
  | .true, .true, .false, .true => rfl
  | .true, .true, .true, .false => rfl
  | .true, .true, .true, .true => rfl

theorem reuseProductInTwoTargets (product first second : Bool) :
    Eq (bitXor (bitXor second first) (bitXor first product)) (bitXor second product) :=
  match product, first, second with
  | .false, .false, .false => rfl
  | .false, .false, .true => rfl
  | .false, .true, .false => rfl
  | .false, .true, .true => rfl
  | .true, .false, .false => rfl
  | .true, .false, .true => rfl
  | .true, .true, .false => rfl
  | .true, .true, .true => rfl

theorem combineCczSharedPair (a b c d : Bool) :
    Eq (bitXor (markedBit a b c) (markedBit a b d)) (markedBit a b (bitXor c d)) :=
  match a, b, c, d with
  | .false, .false, .false, .false => rfl
  | .false, .false, .false, .true => rfl
  | .false, .false, .true, .false => rfl
  | .false, .false, .true, .true => rfl
  | .false, .true, .false, .false => rfl
  | .false, .true, .false, .true => rfl
  | .false, .true, .true, .false => rfl
  | .false, .true, .true, .true => rfl
  | .true, .false, .false, .false => rfl
  | .true, .false, .false, .true => rfl
  | .true, .false, .true, .false => rfl
  | .true, .false, .true, .true => rfl
  | .true, .true, .false, .false => rfl
  | .true, .true, .false, .true => rfl
  | .true, .true, .true, .false => rfl
  | .true, .true, .true, .true => rfl

theorem multiplyUnitAndUncompute {F : Type} (s : Scalar F) (scale inv value : F)
    (h : Eq (s.mul scale inv) s.one) : Eq (s.mul (s.mul value inv) scale) value :=
  Eq.trans (s.mulComm (s.mul value inv) scale)
    (Eq.trans (congrArg (s.mul scale) (s.mulComm value inv))
      (leftCancelInverse s inv scale value h))

#print axioms combineSharedControl
#print axioms reuseProductInTwoTargets
#print axioms combineCczSharedPair
#print axioms multiplyUnitAndUncompute

end TwoAnchorCompletion
