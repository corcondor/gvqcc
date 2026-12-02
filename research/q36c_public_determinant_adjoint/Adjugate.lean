import Std
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace PublicDetAdjoint
section Algebra
variable {R : Type}
variable (add mul : R → R → R) (zero one : R)

theorem cancel_middle
    (aa : ∀ x y z, add (add x y) z = add x (add y z))
    (ac : ∀ x y, add x y = add y x)
    (zz : ∀ x, add x x = zero)
    (az : ∀ x, add x zero = x)
    (u v w : R) :
    add (add u v) (add w v) = add u w := by
  calc
    _ = add u (add v (add w v)) := aa u v (add w v)
    _ = add u (add (add v w) v) := by rw [aa v w v]
    _ = add u (add w (add v v)) := by rw [ac v w, aa w v v]
    _ = add u w := by rw [zz v, az w]

theorem recover_left
    (aa : ∀ x y z, add (add x y) z = add x (add y z))
    (ac : ∀ x y, add x y = add y x)
    (zz : ∀ x, add x x = zero)
    (az : ∀ x, add x zero = x)
    (ma : ∀ x y z, mul (mul x y) z = mul x (mul y z))
    (mc : ∀ x y, mul x y = mul y x)
    (ld : ∀ x y z, mul x (add y z) = add (mul x y) (mul x z))
    (a b c d p q : R) :
    add (mul d (add (mul a p) (mul b q))) (mul b (add (mul c p) (mul d q))) =
      mul (add (mul a d) (mul b c)) p := by
  calc
    _ = add (add (mul (mul a d) p) (mul (mul b d) q))
            (add (mul (mul b c) p) (mul (mul b d) q)) := by
      rw [ld d, ld b, ← ma d a p, ← ma d b q,
        ← ma b c p, ← ma b d q, mc d a, mc d b]
    _ = add (mul (mul a d) p) (mul (mul b c) p) :=
      cancel_middle add zero aa ac zz az _ _ _
    _ = mul (add (mul a d) (mul b c)) p := by
      rw [mc (add (mul a d) (mul b c)) p, ld p, mc p (mul a d), mc p (mul b c)]

theorem recover_right
    (aa : ∀ x y z, add (add x y) z = add x (add y z))
    (ac : ∀ x y, add x y = add y x)
    (zz : ∀ x, add x x = zero)
    (az : ∀ x, add x zero = x)
    (ma : ∀ x y z, mul (mul x y) z = mul x (mul y z))
    (mc : ∀ x y, mul x y = mul y x)
    (ld : ∀ x y z, mul x (add y z) = add (mul x y) (mul x z))
    (a b c d p q : R) :
    add (mul c (add (mul a p) (mul b q))) (mul a (add (mul c p) (mul d q))) =
      mul (add (mul a d) (mul b c)) q := by
  have h := recover_left add mul zero aa ac zz az ma mc ld d c b a q p
  rw [ac (mul d q) (mul c p), ac (mul b q) (mul a p),
      ac (mul a (add (mul c p) (mul d q))) (mul c (add (mul a p) (mul b q))),
      mc d a, mc c b] at h
  exact h

theorem public_inverse
    (ma : ∀ x y z, mul (mul x y) z = mul x (mul y z))
    (ou : ∀ x, mul one x = x)
    (di delta p : R) (h : mul di delta = one) :
    mul di (mul delta p) = p := by
  rw [← ma di delta p, h, ou p]
end Algebra

def x (a b : Bool) := Bool.xor a b
def m (a b : Bool) := Bool.and a b
theorem mask_linearity (c a b : Bool) :
    m c (x a b) = x (m c a) (m c b) := by
  cases c <;> cases a <;> cases b <;> decide
theorem phase_repay (s p q u v : Bool) :
    x (x s (x (m p u) (m q v))) (x (m p u) (m q v)) = s := by
  cases s <;> cases p <;> cases q <;> cases u <;> cases v <;> decide
theorem rankone_mask (a b c d : Bool) :
    m (x a b) (m c d) = x (m a (m c d)) (m b (m c d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

def gmul : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b =>
    Nat.xor (if b % 2 = 1 then a else 0)
      (gmul n (if a < 2048 then a*2 else Nat.xor (a*2) 4179) (b/2))
def fmul (a b : Nat) := gmul 12 a b
def bit (x i : Nat) := x / (2^i) % 2 == 1
def tensor : List (Nat × Nat × Nat) := [(321,321,2933),(272,272,1447),(2016,2016,2420),(81,81,3794),(1697,1697,3283),(1776,1776,1958),(3855,3855,1022),(592,592,3494),(608,608,2315),(3423,3423,3672),(3439,3439,1197),(48,48,1875),(2617,2617,3352),(2282,2282,301),(1636,1636,225),(723,723,3125),(3165,3165,460),(3726,3726,3284),(3879,3879,99),(2162,2162,2384),(156,156,1263),(1877,1877,2355),(4027,4027,3519),(2286,2286,3548),(393,393,1755),(820,820,439),(510,510,762),(701,701,1900),(119,119,845),(714,714,1430),(3943,3943,3),(2300,2300,1275),(3982,3982,3570),(1947,1947,1272),(233,233,2313),(1906,1906,2314),(729,729,1070),(318,318,415),(218,218,2936),(999,999,1457),(515,515,2791),(484,484,3785)]
def coeff (i j : Nat) :=
  tensor.foldl (fun s (a,b,c) => if bit a i && bit b j then Nat.xor s c else s) 0
theorem tensor42 : tensor.length = 42 ∧
  (List.range 12).all (fun i => (List.range 12).all
    (fun j => coeff i j == fmul (2^i) (2^j))) = true := by decide

def ws : List (Nat × Nat) :=
 [(74,1010),(1421,632),(3536,1997),(1463,1235),(3772,3676),
  (1971,1010),(2974,1404),(3350,2036),(334,3303),(2819,792)]
def evalW (a b v : Nat) :=
  Nat.xor a (fmul v (Nat.xor b (fmul a v)))
def determinantAt (v : Nat) :=
  ws.foldl (fun s (a,b) => fmul s (evalW a b v)) 1
theorem public_determinants_nonzero :
    (List.range 34).all (fun v => !(determinantAt v == 0)) = true := by decide
theorem actual_counts :
    (480+24*16+24 : Nat) = 888 ∧
    (480+24*34+24 : Nat) = 1320 ∧
    8*16*42=5376 ∧ 4*16*42=2688 ∧ 8*34*42=11424 ∧ 4*34*42=5712 := by decide
#print axioms recover_left
#print axioms recover_right
#print axioms public_inverse
#print axioms mask_linearity
#print axioms phase_repay
#print axioms rankone_mask
#print axioms tensor42
#print axioms public_determinants_nonzero
#print axioms actual_counts
end PublicDetAdjoint
