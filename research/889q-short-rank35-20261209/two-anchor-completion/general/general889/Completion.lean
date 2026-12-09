-- SPDX-License-Identifier: Apache-2.0
prelude
import Init.Prelude

namespace TwoAnchorCompletion

/- These are the scalar laws used by the local identities. The construction
   of GF(4096), BM, and the serialised gates are outside this theorem file. -/
structure Scalar (F : Type) where
  zero : F
  one : F
  add : F → F → F
  mul : F → F → F
  addZero : (a : F) → Eq (add a zero) a
  selfAdd : (a : F) → Eq (add a a) zero
  addComm : (a b : F) → Eq (add a b) (add b a)
  exchange : (a b c d : F) → Eq (add (add a b) (add c d)) (add (add a c) (add b d))
  mulZero : (a : F) → Eq (mul a zero) zero
  oneMul : (a : F) → Eq (mul one a) a
  mulAssoc : (a b c : F) → Eq (mul (mul a b) c) (mul a (mul b c))
  mulComm : (a b : F) → Eq (mul a b) (mul b a)
  commuteLeft : (a b c : F) → Eq (mul a (mul b c)) (mul b (mul a c))
  leftDist : (a b c : F) → Eq (mul a (add b c)) (add (mul a b) (mul a c))
  rightDist : (a b c : F) → Eq (mul (add a b) c) (add (mul a c) (mul b c))

theorem combine {F : Type} (s : Scalar F) {a b c d : F} (h₁ : Eq a c) (h₂ : Eq b d) :
    Eq (s.add a b) (s.add c d) :=
  Eq.trans (congrArg (fun y => s.add y b) h₁) (congrArg (s.add c) h₂)

inductive Ix : Nat → Type where
  | first {n : Nat} : Ix (.succ n)
  | next {n : Nat} : Ix n → Ix (.succ n)

def offset {n : Nat} : Ix n → Nat
  | .first => .zero
  | .next i => .succ (offset i)

theorem projectTerm {F : Type} (s : Scalar F) (q u v w a b : F) :
    Eq (s.mul q (s.add (s.add w (s.mul a v)) (s.mul b u)))
       (s.add (s.add (s.mul q w) (s.mul a (s.mul q v))) (s.mul b (s.mul q u))) :=
  Eq.trans (s.leftDist q (s.add w (s.mul a v)) (s.mul b u))
    (combine s (Eq.trans (s.leftDist q w (s.mul a v))
      (congrArg (s.add (s.mul q w)) (s.commuteLeft q a v))) (s.commuteLeft q b u))

def residual {F : Type} (s : Scalar F) (r : Nat → F) (a b : F) (i : Nat) : F :=
  s.add (s.add (r (.succ (.succ i))) (s.mul a (r (.succ i)))) (s.mul b (r i))

theorem nextZero {F : Type} (s : Scalar F) (r : Nat → F) (a b : F) (i : Nat)
    (h₀ : Eq (r i) s.zero) (h₁ : Eq (r (.succ i)) s.zero) (step : Eq (residual s r a b i) s.zero) :
    Eq (r (.succ (.succ i))) s.zero :=
  let left := r (.succ (.succ i))
  let vanish₁ := Eq.trans (congrArg (s.mul a) h₁) (s.mulZero a)
  let vanish₀ := Eq.trans (congrArg (s.mul b) h₀) (s.mulZero b)
  let reduction := Eq.trans (combine s (Eq.trans (congrArg (s.add left) vanish₁) (s.addZero left)) vanish₀)
                             (s.addZero left)
  Eq.trans (Eq.symm reduction) step

/-- The two original boundary equations and the projected residuals imply
    two zero residuals at every successive boundary of the prefix. -/
theorem restoreResiduals {F : Type} (s : Scalar F) (r : Nat → F) (a b : F) :
    (n : Nat) → ((i : Ix n) → Eq (residual s r a b (offset i)) s.zero) →
    Eq (r .zero) s.zero → Eq (r (.succ .zero)) s.zero →
    And (Eq (r n) s.zero) (Eq (r (.succ n)) s.zero)
  | .zero, _, h₀, h₁ => And.intro h₀ h₁
  | .succ n, steps, h₀, h₁ =>
    restoreResiduals s (fun i => r (.succ i)) a b n (fun i => steps (.next i)) h₁
      (nextZero s r a b .zero h₀ h₁ (steps .first))

theorem firstRow {F : Type} (s : Scalar F) (a b c d r t : F) :
    Eq (s.add (s.mul a (s.add (s.mul d r) (s.mul b t))) (s.mul b (s.add (s.mul c r) (s.mul a t))))
       (s.mul (s.add (s.mul a d) (s.mul b c)) r) :=
  let ar := s.mul a (s.mul d r)
  let bt := s.mul a (s.mul b t)
  let cr := s.mul b (s.mul c r)
  let at := s.mul b (s.mul a t)
  let expanded := combine s (s.leftDist a (s.mul d r) (s.mul b t)) (s.leftDist b (s.mul c r) (s.mul a t))
  let swapped := s.exchange ar bt cr at
  let cancel := Eq.trans (congrArg (s.add bt) (s.commuteLeft b a t)) (s.selfAdd bt)
  let collect := Eq.trans (s.rightDist (s.mul a d) (s.mul b c) r)
    (combine s (s.mulAssoc a d r) (s.mulAssoc b c r))
  Eq.trans expanded (Eq.trans swapped (Eq.trans (congrArg (s.add (s.add ar cr)) cancel)
    (Eq.trans (s.addZero (s.add ar cr)) (Eq.symm collect))))

theorem determinantSolve {F : Type} (s : Scalar F) (a b c d r t : F) :
    let det := s.add (s.mul a d) (s.mul b c)
    let x := s.add (s.mul d r) (s.mul b t)
    let y := s.add (s.mul c r) (s.mul a t)
    And (Eq (s.add (s.mul a x) (s.mul b y)) (s.mul det r))
        (Eq (s.add (s.mul c x) (s.mul d y)) (s.mul det t)) :=
  let x := s.add (s.mul d r) (s.mul b t)
  let y := s.add (s.mul c r) (s.mul a t)
  let reorder := combine s (congrArg (s.mul d) (s.addComm (s.mul c r) (s.mul a t)))
                            (congrArg (s.mul c) (s.addComm (s.mul d r) (s.mul b t)))
  let det := combine s (s.mulComm d a) (s.mulComm c b)
  And.intro (firstRow s a b c d r t)
    (Eq.trans (s.addComm (s.mul c x) (s.mul d y)) (Eq.trans reorder
      (Eq.trans (firstRow s d c b a t r) (congrArg (fun z => s.mul z t) det))))

theorem normaliseRow {F : Type} (s : Scalar F) (a b x y inv det target : F)
    (solved : Eq (s.add (s.mul a x) (s.mul b y)) (s.mul det target))
    (inverse : Eq (s.mul inv det) s.one) :
    Eq (s.add (s.mul a (s.mul inv x)) (s.mul b (s.mul inv y))) target :=
  Eq.trans (combine s (s.commuteLeft a inv x) (s.commuteLeft b inv y))
    (Eq.trans (Eq.symm (s.leftDist inv (s.mul a x) (s.mul b y)))
      (Eq.trans (congrArg (s.mul inv) solved)
        (Eq.trans (Eq.symm (s.mulAssoc inv det target))
          (Eq.trans (congrArg (fun z => s.mul z target) inverse) (s.oneMul target)))))

/-- The numerator and derivative of the locator can share a projective scale. -/
theorem scaleForney {F : Type} (s : Scalar F) (scale num deriv value : F)
    (h : Eq (s.mul value deriv) num) :
    Eq (s.mul value (s.mul scale deriv)) (s.mul scale num) :=
  Eq.trans (s.commuteLeft value scale deriv) (congrArg (s.mul scale) h)

#print axioms projectTerm
#print axioms restoreResiduals
#print axioms determinantSolve
#print axioms normaliseRow
#print axioms scaleForney

end TwoAnchorCompletion
