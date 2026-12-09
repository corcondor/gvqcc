-- SPDX-License-Identifier: Apache-2.0
prelude
import Completion

namespace TwoAnchorCompletion

theorem artinSchreierRoot {F : Type} (s : Scalar F) (a b z : F)
    (normalised : Eq (s.mul (s.mul a a) (s.add (s.mul z z) z)) b) :
    let x := s.mul a z
    Eq (s.add (s.add (s.mul x x) (s.mul a x)) b) s.zero :=
  have square : Eq (s.mul (s.mul a z) (s.mul a z)) (s.mul (s.mul a a) (s.mul z z)) :=
    Eq.trans (s.mulAssoc a z (s.mul a z))
      (Eq.trans (congrArg (s.mul a) (s.commuteLeft z a z))
        (Eq.symm (s.mulAssoc a a (s.mul z z))))
  have linear : Eq (s.mul a (s.mul a z)) (s.mul (s.mul a a) z) :=
    Eq.symm (s.mulAssoc a a z)
  have expand :=
    Eq.trans (combine s square linear)
      (Eq.symm (s.leftDist (s.mul a a) (s.mul z z) z))
  Eq.trans (congrArg (fun y => s.add y b) (Eq.trans expand normalised)) (s.selfAdd b)

#print axioms artinSchreierRoot

end TwoAnchorCompletion
