import Std

set_option maxRecDepth 100000
set_option maxHeartbeats 0

namespace JointElliptic

-- All Boolean laws are checked by the kernel (not native_decide).
theorem commonFactor (f a b : Bool) :
    Bool.xor (f && a) (f && b) = (f && Bool.xor a b) := by
  cases f <;> cases a <;> cases b <;> decide

theorem polarCorrection (a b : Bool) :
    (a && b) = Bool.xor (a && Bool.xor a b) a := by
  cases a <;> cases b <;> decide

def xorSum : List Bool → Bool
  | [] => false
  | x :: xs => Bool.xor x (xorSum xs)

def maskedSum (f : Bool) : List Bool → Bool
  | [] => false
  | x :: xs => Bool.xor (f && x) (maskedSum f xs)

-- Arbitrarily many contracted terms with a common linear form.
theorem maskedSum_eq (f : Bool) (xs : List Bool) :
    maskedSum f xs = (f && xorSum xs) := by
  induction xs with
  | nil => cases f <;> rfl
  | cons x xs ih =>
      simp only [maskedSum, xorSum, ih]
      exact commonFactor f x (xorSum xs)

theorem scatterFactor (a b c d : Bool) :
    Bool.xor ((a && b) && c) ((a && b) && d) =
      ((a && b) && Bool.xor c d) := by
  exact commonFactor (a && b) c d

-- Contravariant control transport through CX x -> y.
theorem pullbackCX (a b x y : Bool) :
    Bool.xor (a && x) (b && y) =
    Bool.xor (Bool.xor a b && x) (b && Bool.xor y x) := by
  cases a <;> cases b <;> cases x <;> cases y <;> decide

-- Covariant output transport through the same CX.
theorem pushforwardCX (x y u v : Bool) :
    Bool.xor (Bool.xor y v) (Bool.xor x u) =
    Bool.xor (Bool.xor y x) (Bool.xor v u) := by
  cases x <;> cases y <;> cases u <;> cases v <;> decide

def addProduct (x a b c : Bool) := Bool.xor x ((a && b) && c)

-- Used only after the separate orthogonality tests establish unchanged controls.
theorem combineProducts (x a b d c : Bool) :
    addProduct (addProduct x a b c) a d c =
    addProduct x a (Bool.xor b d) c := by
  cases x <;> cases a <;> cases b <;> cases d <;> cases c <;> decide

theorem commuteProducts (x a b c d e f : Bool) :
    addProduct (addProduct x a b c) d e f =
    addProduct (addProduct x d e f) a b c := by
  cases x <;> cases a <;> cases b <;> cases c <;>
    cases d <;> cases e <;> cases f <;> decide

theorem phaseEcho (m d f : Bool) :
    Bool.xor (m && d) (m && Bool.xor d f) = (m && f) := by
  cases m <;> cases d <;> cases f <;> decide

-- If the modified coordinate cannot change an observed bit, its Z-phase is unchanged.
theorem untouchedPhase (m x delta : Bool) (h : delta = false) :
    (m && Bool.xor x delta) = (m && x) := by
  subst delta
  cases m <;> cases x <;> decide

-- Equality of finite sums of a coefficient table extends by bilinearity.
def rowEval (f : Nat → Nat → Bool) (i : Nat) : List Nat → Bool
  | [] => false
  | j :: js => Bool.xor (f i j) (rowEval f i js)

def tableEval (f : Nat → Nat → Bool) (js : List Nat) : List Nat → Bool
  | [] => false
  | i :: is => Bool.xor (rowEval f i js) (tableEval f js is)

theorem rowEval_congr (f g : Nat → Nat → Bool)
    (h : ∀ i j, f i j = g i j) (i : Nat) (js : List Nat) :
    rowEval f i js = rowEval g i js := by
  induction js with
  | nil => rfl
  | cons j js ih => simp only [rowEval, h i j, ih]

theorem tableEval_congr (f g : Nat → Nat → Bool)
    (h : ∀ i j, f i j = g i j) (js is : List Nat) :
    tableEval f js is = tableEval g js is := by
  induction is with
  | nil => rfl
  | cons i is ih =>
      simp only [tableEval, rowEval_congr f g h i js, ih]

-- Exact coefficient certificate for the rank-42 tensor at PR394 head.
def gfStep (a : Nat) : Nat :=
  let b := a * 2
  if b.testBit 12 then Nat.xor b 4179 else b

def gfMulAux : Nat → Nat → Nat → Nat → Nat
  | 0, _, _, c => c
  | n+1, a, b, c =>
      gfMulAux n (gfStep a) (b / 2) (if b.testBit 0 then Nat.xor c a else c)

def gfMul (a b : Nat) : Nat := gfMulAux 12 a b 0

def ellipticTensor : List (Nat × Nat) := [(16, 285), (2636, 66), (2652, 351), (3871, 3465), (3892, 362), (43, 3299), (3519, 1680), (2758, 1085), (1913, 685), (1071, 140), (396, 142), (1443, 2), (3061, 1468), (1256, 1537), (3869, 957), (417, 2327), (2046, 2155), (1631, 380), (459, 1044), (464, 2075), (27, 3087), (527, 445), (2444, 2852), (2947, 2713), (1381, 379), (3598, 2951), (2923, 3017), (1790, 2245), (3324, 309), (2562, 834), (923, 2494), (754, 2738), (361, 2187), (935, 3114), (3246, 778), (3849, 1096), (308, 3466), (2318, 2920), (2106, 3712), (659, 416), (1440, 2146), (1843, 2760)]

def evalBasis (i j : Nat) : Nat :=
  ellipticTensor.foldl (fun a z =>
    if z.1.testBit i && z.1.testBit j then Nat.xor a z.2 else a) 0

def basisCertificate : Bool :=
  (List.range 12).all (fun i =>
    (List.range 12).all (fun j =>
      decide (evalBasis i j = gfMul (2 ^ i) (2 ^ j))))

theorem ellipticTensor_length : ellipticTensor.length = 42 := by decide
theorem ellipticTensor_basis : basisCertificate = true := by decide

#print axioms commonFactor
#print axioms polarCorrection
#print axioms maskedSum_eq
#print axioms scatterFactor
#print axioms pullbackCX
#print axioms pushforwardCX
#print axioms combineProducts
#print axioms commuteProducts
#print axioms phaseEcho
#print axioms untouchedPhase
#print axioms rowEval_congr
#print axioms tableEval_congr
#print axioms ellipticTensor_length
#print axioms ellipticTensor_basis

end JointElliptic
