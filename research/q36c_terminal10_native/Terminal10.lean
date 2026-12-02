import Std
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace Terminal10

section Generic
variable {R : Type}
variable (add mul : R → R → R)

theorem rearrange
    (ma : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (mc : ∀ a b, mul a b = mul b a)
    (l w c p : R) :
    mul (mul l w) (mul c p) = mul (mul l c) (mul w p) := by
  calc
    _ = mul l (mul w (mul c p)) := ma l w (mul c p)
    _ = mul l (mul (mul w c) p) := by rw [ma w c p]
    _ = mul l (mul (mul c w) p) := by rw [mc w c]
    _ = mul l (mul c (mul w p)) := by rw [ma c w p]
    _ = mul (mul l c) (mul w p) := (ma l c (mul w p)).symm

theorem pair_low
    (ma : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (mc : ∀ a b, mul a b = mul b a)
    (a w c p q : R) :
    add (mul a (mul c p)) (mul w q) =
    add (mul (mul c a) p) (mul w q) := by
  rw [← ma a c p, mc a c]

theorem pair_high
    (ac : ∀ a b, add a b = add b a)
    (ma : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (mc : ∀ a b, mul a b = mul b a)
    (ld : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (beta l w c p e : R) :
    add (mul (mul beta (mul l c)) e) (mul (mul l w) (mul c p)) =
    mul (mul l c) (add (mul w p) (mul beta e)) := by
  calc
    _ = add (mul (mul l c) (mul beta e)) (mul (mul l w) (mul c p)) := by
      rw [mc beta (mul l c), ma (mul l c) beta e]
    _ = add (mul (mul l c) (mul beta e)) (mul (mul l c) (mul w p)) := by
      rw [rearrange mul ma mc l w c p]
    _ = add (mul (mul l c) (mul w p)) (mul (mul l c) (mul beta e)) := ac _ _
    _ = mul (mul l c) (add (mul w p) (mul beta e)) := (ld _ _ _).symm

structure PairInput (R : Type) where
  a : R
  beta : R
  l : R
  w : R
structure State (R : Type) where
  c : R
  p : R
  q : R

def denormalize (s : State R) : State R := ⟨s.c, mul s.c s.p, s.q⟩
def normalized (s : State R) (t : PairInput R) : State R :=
  let e := add (mul (mul s.c t.a) s.p) (mul t.w s.q)
  ⟨mul t.l s.c, add (mul t.w s.p) (mul t.beta e), e⟩
def original (s : State R) (t : PairInput R) : State R :=
  let e := add (mul t.a s.p) (mul t.w s.q)
  ⟨mul t.l s.c, add (mul (mul t.beta (mul t.l s.c)) e) (mul (mul t.l t.w) s.p), e⟩

theorem pair_transport
    (ac : ∀ a b, add a b = add b a)
    (ma : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (mc : ∀ a b, mul a b = mul b a)
    (ld : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (s : State R) (t : PairInput R) :
    denormalize mul (normalized add mul s t) =
      original add mul (denormalize mul s) t := by
  simp only [denormalize, normalized, original]
  rw [pair_low add mul ma mc]
  rw [pair_high add mul ac ma mc ld]

theorem transport_list
    (ac : ∀ a b, add a b = add b a)
    (ma : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (mc : ∀ a b, mul a b = mul b a)
    (ld : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (ts : List (PairInput R)) (s : State R) :
    denormalize mul (ts.foldl (normalized add mul) s) =
      ts.foldl (original add mul) (denormalize mul s) := by
  induction ts generalizing s with
  | nil => rfl
  | cons t ts ih =>
    simp only [List.foldl_cons]
    rw [ih (normalized add mul s t), pair_transport add mul ac ma mc ld]
end Generic

def gmul : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b =>
    Nat.xor (if b % 2 = 1 then a else 0)
      (gmul n (if a < 2048 then a * 2 else Nat.xor (a * 2) 4179) (b / 2))
def fmul (a b : Nat) := gmul 12 a b
def bit (x i : Nat) : Bool := ((x / (2^i)) % 2 == 1)
def tensor : List (Nat × Nat × Nat) := [(321,321,2933),(272,272,1447),(2016,2016,2420),(81,81,3794),(1697,1697,3283),(1776,1776,1958),(3855,3855,1022),(592,592,3494),(608,608,2315),(3423,3423,3672),(3439,3439,1197),(48,48,1875),(2617,2617,3352),(2282,2282,301),(1636,1636,225),(723,723,3125),(3165,3165,460),(3726,3726,3284),(3879,3879,99),(2162,2162,2384),(156,156,1263),(1877,1877,2355),(4027,4027,3519),(2286,2286,3548),(393,393,1755),(820,820,439),(510,510,762),(701,701,1900),(119,119,845),(714,714,1430),(3943,3943,3),(2300,2300,1275),(3982,3982,3570),(1947,1947,1272),(233,233,2313),(1906,1906,2314),(729,729,1070),(318,318,415),(218,218,2936),(999,999,1457),(515,515,2791),(484,484,3785)]
def coeff (i j : Nat) : Nat :=
  tensor.foldl (fun s (a,b,c) => if bit a i && bit b j then Nat.xor s c else s) 0
theorem tensor42 : tensor.length = 42 ∧
  (List.range 12).all (fun i => (List.range 12).all
    (fun j => coeff i j == fmul (2^i) (2^j))) = true := by decide

def weights : List (Nat × Nat × Nat × Nat × Nat) :=
 [(74,1010,1421,632,1275),(3536,1997,1463,1235,2840),
  (3772,3676,1971,1010,2040),(2974,1404,3350,2036,956),
  (334,3303,2819,792,1311)]
theorem five_public_pairs :
  weights.all (fun (a,b,d,e,l) => (fmul a l == d) && (fmul b l == e)) = true := by decide
theorem five_scalings :
  fmul 1 1275 = 1275 ∧ fmul 1275 2840 = 2173 ∧
  fmul 2173 2040 = 2663 ∧ fmul 2663 956 = 3053 ∧
  fmul (fmul 3053 1311) 1396 = 1 ∧
  fmul 1275 3156 = 1 ∧ fmul 2173 3083 = 1 ∧
  fmul 2663 824 = 1 ∧ fmul 3053 871 = 1 := by decide
theorem measurement_linear (m a b : Bool) :
    Bool.and m (Bool.xor a b) = Bool.xor (Bool.and m a) (Bool.and m b) := by
  cases m <;> cases a <;> cases b <;> decide
theorem paid_forward : (115 + 130 : Nat) * 42 = 10290 := by decide
theorem paid_clean : (115 + 130 + 115 : Nat) * 42 = 15120 := by decide
theorem paid_original : (295 : Nat) * 42 = 12390 := by decide
theorem clean_penalty : (15120 - 12390 : Nat) = 2730 := by decide
#print axioms pair_transport
#print axioms transport_list
#print axioms tensor42
#print axioms five_public_pairs
#print axioms five_scalings
#print axioms measurement_linear
#print axioms paid_forward
#print axioms paid_clean
#print axioms paid_original
#print axioms clean_penalty
end Terminal10
