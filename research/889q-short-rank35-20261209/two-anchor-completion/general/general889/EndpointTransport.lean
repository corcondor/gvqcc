-- SPDX-License-Identifier: Apache-2.0
prelude
import Completion

namespace TwoAnchorCompletion

def endpoint {F : Type} (s : Scalar F) (initial pointSquared q n : F) : F :=
  s.add (s.mul initial q) (s.mul pointSquared n)

theorem endpointRowAdd {F : Type} (s : Scalar F) (d z q n q' n' factor : F) :
    Eq (endpoint s d z (s.add q (s.mul factor q')) (s.add n (s.mul factor n')))
       (s.add (endpoint s d z q n) (s.mul factor (endpoint s d z q' n'))) :=
  Eq.trans (combine s (s.leftDist d q (s.mul factor q')) (s.leftDist z n (s.mul factor n')))
    (Eq.trans (s.exchange (s.mul d q) (s.mul d (s.mul factor q'))
                          (s.mul z n) (s.mul z (s.mul factor n')))
      (combine s rfl (Eq.trans (combine s (s.commuteLeft d factor q') (s.commuteLeft z factor n'))
                               (Eq.symm (s.leftDist factor (s.mul d q') (s.mul z n'))))))

theorem endpointShift {F : Type} (s : Scalar F) (d z q n point : F) :
    Eq (endpoint s d z (s.mul point q) (s.mul point n))
       (s.mul point (endpoint s d z q n)) :=
  Eq.trans (combine s (s.commuteLeft d point q) (s.commuteLeft z point n))
    (Eq.symm (s.leftDist point (s.mul d q) (s.mul z n)))

theorem endpointLift {F : Type} (s : Scalar F) (u w alpha beta root quotient : F)
    (coef : Eq (s.add alpha (s.mul root beta)) quotient)
    (divided : Eq (s.mul quotient u) w) :
    Eq (s.add w (s.add (s.mul alpha u) (s.mul beta (s.mul root u)))) s.zero :=
  have h : Eq (s.mul (s.mul root beta) u) (s.mul beta (s.mul root u)) :=
    Eq.trans (s.mulAssoc root beta u) (s.commuteLeft root beta u)
  Eq.trans (congrArg (s.add w) (combine s rfl (Eq.symm h)))
    (Eq.trans (congrArg (s.add w) (Eq.symm (s.rightDist alpha (s.mul root beta) u)))
      (Eq.trans (congrArg (fun x => s.add w (s.mul x u)) coef)
        (Eq.trans (congrArg (s.add w) divided) (s.selfAdd w))))

theorem interpolationPointwise {F : Type} (s : Scalar F) (a b r q p : F) :
    Eq (s.add p (s.mul (s.add a (s.mul b r)) q))
       (s.add p (s.add (s.mul a q) (s.mul b (s.mul r q)))) :=
  congrArg (s.add p) (Eq.trans (s.rightDist a (s.mul b r) q)
    (combine s rfl (s.mulAssoc b r q)))

#print axioms endpointRowAdd
#print axioms endpointShift
#print axioms endpointLift
#print axioms interpolationPointwise

end TwoAnchorCompletion
