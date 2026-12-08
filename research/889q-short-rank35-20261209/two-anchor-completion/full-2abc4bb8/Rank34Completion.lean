-- SPDX-License-Identifier: Apache-2.0
prelude
import Init.Prelude

namespace Rank34Completion

inductive Ix : Nat → Type where
  | first {n : Nat} : Ix (.succ n)
  | next {n : Nat} : Ix n → Ix (.succ n)

def offset {n : Nat} : Ix n → Nat
  | .first => .zero
  | .next i => .succ (offset i)

structure Scalar (F : Type) where
  zero : F
  one : F
  add : F → F → F
  mul : F → F → F
  selfAdd : (a : F) → Eq (add a a) zero
  addZero : (a : F) → Eq (add a zero) a
  mulZero : (a : F) → Eq (mul a zero) zero
  oneMul : (a : F) → Eq (mul one a) a
  mulAssoc : (a b c : F) → Eq (mul (mul a b) c) (mul a (mul b c))
  mulComm : (a b : F) → Eq (mul a b) (mul b a)
  leftDist : (a b c : F) → Eq (mul a (add b c)) (add (mul a b) (mul a c))

def pow {F : Type} (s : Scalar F) (x : F) : Nat → F
  | .zero => s.one
  | .succ n => s.mul (pow s x n) x

/-- One erasure factor acts on a geometric moment sequence by multiplication
    with that factor evaluated at the true support point. -/
theorem filterTerm {F : Type} (s : Scalar F) (a x anchor : F) (k : Nat) :
    Eq (s.add (s.mul a (pow s x (.succ k))) (s.mul (s.mul a (pow s x k)) anchor))
       (s.mul (s.mul a (pow s x k)) (s.add x anchor)) :=
  Eq.trans (congrArg (fun y => s.add y (s.mul (s.mul a (pow s x k)) anchor))
    (Eq.symm (s.mulAssoc a (pow s x k) x)))
    (Eq.symm (s.leftDist (s.mul a (pow s x k)) x anchor))

theorem vanishesAtErasure {F : Type} (s : Scalar F) (a x : F) (k : Nat) :
    Eq (s.add (s.mul a (pow s x (.succ k))) (s.mul (s.mul a (pow s x k)) x)) s.zero :=
  Eq.trans (filterTerm s a x x k)
    (Eq.trans (congrArg (s.mul (s.mul a (pow s x k))) (s.selfAdd x))
      (s.mulZero (s.mul a (pow s x k))))

theorem divideByLocator {F : Type} (s : Scalar F) (inv locator scaledAmplitude : F)
    (h : Eq (s.mul inv locator) s.one) :
    Eq (s.mul inv (s.mul locator scaledAmplitude)) scaledAmplitude :=
  Eq.trans (Eq.symm (s.mulAssoc inv locator scaledAmplitude))
    (Eq.trans (congrArg (fun k => s.mul k scaledAmplitude) h) (s.oneMul scaledAmplitude))

/- The finite form used for the rank-one check. The initial term and all
   checked one-step relations force the terminal term of each prefix. -/
theorem geometricPrefix {F : Type} (s : Scalar F) (ratio : F) :
    (n : Nat) → (values : Nat → F) →
    ((i : Ix n) → Eq (values (.succ (offset i))) (s.mul (values (offset i)) ratio)) →
    Eq (values n) (s.mul (pow s ratio n) (values .zero))
  | .zero, values, _ => Eq.symm (s.oneMul (values .zero))
  | .succ n, values, step =>
    let earlier := geometricPrefix s ratio n (fun i => values (.succ i)) (fun i => step (.next i))
    Eq.trans earlier (Eq.trans (congrArg (s.mul (pow s ratio n)) (step .first))
      (Eq.trans (congrArg (s.mul (pow s ratio n)) (s.mulComm (values .zero) ratio))
        (Eq.symm (s.mulAssoc (pow s ratio n) ratio (values .zero)))))

def xor : Bool → Bool → Bool
  | false, b => b
  | true, false => true
  | true, true => false

/- Systematic interpolation already has the correct contributions at
   the 34 known positions. Replacing the projected outside contribution
   by the true one cancels that projected phase once. -/
theorem phaseReplacement : (inside projected real : Bool) →
    Eq (xor (xor inside projected) (xor projected real)) (xor inside real)
  | false, false, _ => rfl
  | false, true, false => rfl
  | false, true, true => rfl
  | true, false, _ => rfl
  | true, true, false => rfl
  | true, true, true => rfl

#print axioms filterTerm
#print axioms vanishesAtErasure
#print axioms divideByLocator
#print axioms geometricPrefix
#print axioms phaseReplacement

end Rank34Completion
