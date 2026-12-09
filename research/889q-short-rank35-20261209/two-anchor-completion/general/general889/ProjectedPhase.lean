-- SPDX-License-Identifier: Apache-2.0
prelude
import EndpointTransport

namespace TwoAnchorCompletion

theorem leftCancelInverse {F : Type} (s : Scalar F) (a inverse value : F)
    (h : Eq (s.mul inverse a) s.one) : Eq (s.mul inverse (s.mul a value)) value :=
  Eq.trans (Eq.symm (s.mulAssoc inverse a value))
    (Eq.trans (congrArg (fun k => s.mul k value) h) (s.oneMul value))

theorem recoverResidue {F : Type} (s : Scalar F) (x xInv h hInv amplitude numerator : F)
    (hx : Eq (s.mul xInv x) s.one) (hh : Eq (s.mul hInv h) s.one)
    (hn : Eq numerator (s.mul x (s.mul h amplitude))) :
    Eq (s.mul hInv (s.mul xInv numerator)) amplitude :=
  Eq.trans (congrArg (fun n => s.mul hInv (s.mul xInv n)) hn)
    (Eq.trans (congrArg (s.mul hInv) (leftCancelInverse s x xInv (s.mul h amplitude) hx))
      (leftCancelInverse s h hInv amplitude hh))

-- Coefficients in ascending order after translating the evaluation point
-- to zero. Multiplication by the shared linear factor shifts the series.
structure FirstCoefficients (F : Type) where
  c0 : F
  c1 : F
  c2 : F

def timesRootFactor {F : Type} (s : Scalar F) (p : FirstCoefficients F) :
    FirstCoefficients F := ⟨s.zero, p.c0, p.c1⟩

def addCoefficients {F : Type} (s : Scalar F) (p q : FirstCoefficients F) :
    FirstCoefficients F := ⟨s.add p.c0 q.c0, s.add p.c1 q.c1, s.add p.c2 q.c2⟩

theorem cubicRemainderPreservesHasse {F : Type} (s : Scalar F) (rem other : FirstCoefficients F) :
    Eq (addCoefficients s rem (timesRootFactor s (timesRootFactor s (timesRootFactor s other)))) rem :=
  match rem with
  | ⟨a,b,c⟩ =>
    Eq.trans (congrArg (fun k => FirstCoefficients.mk k (s.add b s.zero) (s.add c s.zero)) (s.addZero a))
      (Eq.trans (congrArg (fun k => FirstCoefficients.mk a k (s.add c s.zero)) (s.addZero b))
        (congrArg (fun k => FirstCoefficients.mk a b k) (s.addZero c)))

theorem squareRemainderPreservesHasse {F : Type} (s : Scalar F) (rem other : FirstCoefficients F) :
    let p := addCoefficients s rem (timesRootFactor s (timesRootFactor s other))
    And (Eq p.c0 rem.c0) (Eq p.c1 rem.c1) := And.intro (s.addZero rem.c0) (s.addZero rem.c1)

theorem singleCoincidentGhost {F : Type} (s : Scalar F) (den num : FirstCoefficients F) :
    And (Eq (timesRootFactor s (timesRootFactor s den)).c1 s.zero)
      (And (Eq (timesRootFactor s (timesRootFactor s den)).c2 den.c0)
           (Eq (timesRootFactor s num).c1 num.c0)) := And.intro rfl (And.intro rfl rfl)

def markedBit (root coefficient borrowed : Bool) : Bool := Bool.and (Bool.and root coefficient) borrowed

def bitXor : Bool → Bool → Bool
  | .false, b => b
  | .true, .false => .true
  | .true, .true => .false

theorem cancelBorrowedPhase (root coefficient borrowed maskContribution : Bool) :
    Eq (bitXor (markedBit root coefficient borrowed)
      (markedBit root coefficient (bitXor borrowed maskContribution)))
      (markedBit root coefficient maskContribution) :=
  match root, coefficient, borrowed, maskContribution with
  | .false, _, _, _ => rfl
  | .true, .false, _, _ => rfl
  | .true, .true, .false, .false => rfl
  | .true, .true, .false, .true => rfl
  | .true, .true, .true, .false => rfl
  | .true, .true, .true, .true => rfl

theorem borrowZeroAtRoot (replacement saved : Bool) :
    (root : Bool) → (Eq root true → Eq saved false) →
    Eq (markedBit root true (bitXor saved replacement)) (markedBit root true replacement)
  | .false, _ => rfl
  | .true, h => congrArg (fun bit => markedBit true true (bitXor bit replacement)) (h rfl)

#print axioms recoverResidue
#print axioms cubicRemainderPreservesHasse
#print axioms squareRemainderPreservesHasse
#print axioms singleCoincidentGhost
#print axioms cancelBorrowedPhase
#print axioms borrowZeroAtRoot

end TwoAnchorCompletion
