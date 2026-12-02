import Std
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace PhaseGraph
section Algebra
variable {R : Type}
theorem four_f (add mul : R → R → R)
    (aa : ∀ a b c, add (add a b) c = add a (add b c))
    (ac : ∀ a b, add a b = add b a)
    (ma : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (mc : ∀ a b, mul a b = mul b a)
    (ld : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (a b c d w2 w3 w4 : R) :
    add (mul d (add (mul c (add (mul b a) w2)) (mul w3 a)))
        (mul w4 (add (mul b a) w2)) =
      add (add (add (add (mul (mul a b) (mul c d)) (mul w2 (mul c d)))
        (mul w3 (mul a d))) (mul w4 (mul a b))) (mul w2 w4) := by
  letI : Std.Associative add := ⟨aa⟩
  letI : Std.Commutative add := ⟨ac⟩
  letI : Std.Associative mul := ⟨ma⟩
  letI : Std.Commutative mul := ⟨mc⟩
  simp only [ld]
  ac_rfl

theorem four_g (add mul : R → R → R)
    (ma : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (mc : ∀ a b, mul a b = mul b a)
    (ld : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (a b c w2 w3 : R) :
    add (mul c (add (mul b a) w2)) (mul w3 a) =
    add (add (mul c (mul a b)) (mul w2 c)) (mul w3 a) := by
  rw [ld c (mul b a) w2, mc b a, mc c w2]

theorem four_u (add mul : R → R → R)
    (ma : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (mc : ∀ a b, mul a b = mul b a)
    (ld : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (b c d w3 w4 : R) :
    add (mul d (add (mul c b) w3)) (mul w4 b) =
    add (add (mul b (mul c d)) (mul w3 d)) (mul w4 b) := by
  letI : Std.Associative mul := ⟨ma⟩
  letI : Std.Commutative mul := ⟨mc⟩
  simp only [ld]
  ac_rfl
end Algebra

-- The normalized field multiplication tensor is from PR #620.
def gmul : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b =>
    Nat.xor (if b % 2 = 1 then a else 0)
      (gmul n (if a < 2048 then a * 2 else Nat.xor (a * 2) 4179) (b / 2))

def tensor : List (Nat × Nat) := [(112,751),(135,1158),(197,980),(330,1573),(332,2623),(419,1363),(484,1902),(668,2565),(678,486),(731,342),(831,3926),(866,36),(1040,1537),(1488,875),(1587,1597),(1592,3136),(1634,3696),(1704,2414),(1803,573),(1868,3584),(1890,2160),(1906,2661),(2054,2556),(2224,3181),(2380,1468),(2480,1053),(2582,3467),(2608,2895),(2640,3801),(2709,3341),(2765,3125),(2838,3990),(2916,2520),(2919,3031),(2940,368),(2981,1999),(3029,1312),(3040,3921),(3188,2022),(3326,2568),(3420,957),(4050,2669)]
def evalBasis (i j : Nat) : Nat :=
  tensor.foldl (fun r t => if Nat.testBit t.1 i && Nat.testBit t.1 j then Nat.xor r t.2 else r) 0
def basisRow (i : Nat) : Bool :=
  (List.range 12).all (fun j => evalBasis i j == gmul 12 (2^i) (2^j))
theorem field_basis : (List.range 12).all basisRow = true := by decide

-- HMR phase debt is discharged by a conditional phase with the same predicate.
def x (a b : Bool) : Bool := Bool.xor a b
def a (u v : Bool) : Bool := Bool.and u v
theorem hmr_debt (phase coin value : Bool) :
    x (x phase (a coin value)) (a coin value) = phase := by
  cases phase <;> cases coin <;> cases value <;> decide
theorem stream_product (u v s t : Bool) :
    a (a u v) (x s t) = x (a (a u v) s) (a (a u v) t) := by
  cases u <;> cases v <;> cases s <;> cases t <;> decide
theorem masked_contract (mask u v : Bool) :
    a mask (a u v) = a (a mask u) v := by
  cases mask <;> cases u <;> cases v <;> decide

-- Node indices P2,G,V,F,U for left, then right.
def parents (i : Nat) : List Nat :=
  match i with
  | 1 => [0] | 3 => [0,1] | 4 => [2]
  | 6 => [5] | 8 => [5,6] | 9 => [7] | _ => []
def children (i : Nat) : List Nat :=
  match i with
  | 0 => [1,3] | 1 => [3] | 2 => [4]
  | 5 => [6,8] | 6 => [8] | 7 => [9] | _ => []
def neighbors (i : Nat) : List Nat :=
  match i with
  | 1 => [9,7] | 2 => [9,7] | 3 => [8,6] | 4 => [8,6]
  | 6 => [3,4] | 7 => [1,2] | 8 => [3,4] | 9 => [1,2] | _ => []
def width (i : Nat) : Nat :=
  match i with | 0 | 2 | 5 | 7 => 36 | 3 | 8 => 60 | _ => 48
def liveBits (s : Nat) : Nat :=
  (List.range 10).foldl (fun r i => if Nat.testBit s i then r + width i else r) 0
def allOn (s : Nat) (ids : List Nat) : Bool := ids.all (fun i => Nat.testBit s i)
def visited (l r : Nat) (i : Nat) : Bool := Nat.testBit l i || Nat.testBit r i
-- 0 build; 1 stream; 2 erase.
def replay : List (Nat × Nat) → Nat → Nat → Bool
  | [], l, r => l == 0 && r == 1023
  | (op,i)::rest, l, r =>
    if op == 0 then
      !visited l r i && allOn l (parents i) &&
      (liveBits l + width i <= 265) && replay rest (l + 2^i) r
    else if op == 1 then
      !visited l r i && allOn l (parents i) && allOn l (neighbors i) &&
      (liveBits l + 1 <= 265) && replay rest l (r + 2^i)
    else
      Nat.testBit l i && allOn r (children i) &&
      (neighbors i).all (visited l r) && allOn l (parents i) &&
      replay rest (l - 2^i) (r + 2^i)

def schedule : List (Nat × Nat) :=
  [(0,0),(0,1),(0,2),(0,5),(0,6),(0,7),(1,9),(2,7),
   (0,8),(1,3),(2,1),(2,0),(1,4),(2,2),(2,8),(2,6),(2,5)]
theorem schedule_valid : replay schedule 0 0 = true := by decide
theorem phase_budget : 38 * 42 = 1596 ∧ (1638 - 1596 : Nat) = 42 := by decide
theorem phase4_budget : 6 * 42 = 252 ∧ (798 - 252 : Nat) = 546 := by decide

#print axioms four_f
#print axioms four_g
#print axioms four_u
#print axioms field_basis
#print axioms hmr_debt
#print axioms stream_product
#print axioms masked_contract
#print axioms schedule_valid
#print axioms phase_budget
#print axioms phase4_budget
end PhaseGraph
