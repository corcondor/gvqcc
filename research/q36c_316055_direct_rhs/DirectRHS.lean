import Std
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace DirectRHS

def add (a b : Bool) : Bool := Bool.xor a b
def mul (a b : Bool) : Bool := a && b
theorem rhs_step (q h r d u j : Bool) :
    let f := add (mul q h) r
    let s := add (mul h u) (mul r j)
    let e := add (mul d h) s
    let g := add (add d u) (mul q j)
    e = add (mul f j) (mul h g) := by
  cases q <;> cases h <;> cases r <;> cases d <;> cases u <;> cases j <;> decide

theorem hmr_add (a b m : Bool) :
    mul m (add a b) = add (mul m a) (mul m b) := by
  cases a <;> cases b <;> cases m <;> decide

theorem symmetric_cross (a b : Bool) : add (mul a b) (mul b a) = false := by
  cases a <;> cases b <;> decide

theorem frobenius_update (h g : Bool) :
    mul h (mul h (mul g g)) = mul (mul h g) (mul h g) := by
  cases h <;> cases g <;> decide

-- Transpose the selected middle coefficients of a convolution.
theorem transposeIndex (n L i k j : Nat) (hj : j < n) (hL : L < n) :
    j + k = L + i ↔ (n-1-j)+i = (n-1-L)+k := by
  omega

def gfLoop : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b => Nat.xor (if b % 2 == 1 then a else 0)
    (gfLoop n (Nat.xor (a*2) (if a.testBit 11 then 4179 else 0)) (b/2))
def gf (a b : Nat) := gfLoop 12 a b
def sq (n a : Nat) : Nat := (List.range n).foldl (fun v _ => gf v v) a
def b64 : List Nat := [1,396,1068,1315,1615,811]
def emb (a : Nat) : Nat :=
  (List.range 6).foldl (fun z i => if a.testBit i then Nat.xor z (b64.getD i 0) else z) 0
def terms : List (Nat × Nat × Nat) :=
  [(17,17,29),(8,8,9),(25,25,20),(15,15,22),(56,56,14),
   (55,55,24),(13,13,50),(14,14,63),(3,3,13),(19,19,1),
   (62,62,57),(45,45,56),(44,44,58),(40,40,18),(4,4,40)]
def tensor (i j : Nat) :=
  terms.foldl (fun z t => if t.1.testBit i && t.2.1.testBit j then Nat.xor z t.2.2 else z) 0

theorem gf64_tensor :
    terms.length = 15 ∧
    (List.range 6).all (fun i => (List.range 6).all (fun j =>
      emb (tensor i j) == gf (b64.getD i 0) (b64.getD j 0))) = true := by decide

theorem tower_constants :
    Nat.xor 2 (sq 6 2) = 196 ∧ gf 2 (sq 6 2) = 396 ∧
    emb 54 = 196 ∧ emb 2 = 396 := by decide

theorem inversion_exponents :
    1+2=3 ∧ 2*3+1=7 ∧ 7+8*3=31 ∧ 2*31=62 ∧
    62+1=63 := by decide

theorem resource :
    120+120+24=264 ∧ 261+120+24>287 ∧
    54*42+89=2357 ∧ 21*42+89=971 ∧
    2357-971=1386 ∧ 2+1+2+1+3+6+7=22 ∧
    1+2+2+3+6+7=21 ∧
    63+130+52=245 ∧ 52*42=2184 := by decide

#print axioms rhs_step
#print axioms hmr_add
#print axioms symmetric_cross
#print axioms frobenius_update
#print axioms transposeIndex
#print axioms gf64_tensor
#print axioms tower_constants
#print axioms inversion_exponents
#print axioms resource
end DirectRHS
