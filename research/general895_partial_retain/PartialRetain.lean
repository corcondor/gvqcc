import Lean
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 10000000
namespace PartialRetain

-- Regenerate only the retired dependency, from the retained scalar features.
theorem retained_dependency {A B C D : Type}
    (f : A → B) (g : B → C) (h : A → C → D)
    (a a' : A) (b : B) (r : D) (ha : a' = a) (hb : b = f a)
    (hr : r = h a (g b)) : r = h a' (g (f a')) := by
  rw [ha, ← hb]
  exact hr

theorem phase_repay (a b m p : Bool) :
    Bool.xor (Bool.xor p (m && a && b)) (m && a && b) = p := by
  cases a <;> cases b <;> cases m <;> cases p <;> decide

theorem guarded_repay (g a b m p : Bool) :
    Bool.xor (Bool.xor p (g && m && a && b)) (g && m && a && b) = p := by
  cases g <;> cases a <;> cases b <;> cases m <;> cases p <;> decide

-- Independent small-field arithmetic and actual #501 transported masks.
def xor (a b : Nat) : Nat := Nat.xor a b
def mul8step (st : Nat × Nat) (b : Bool) : Nat × Nat :=
  let u := st.1 * 2
  (if u ≥ 8 then xor u 11 else u, if b then xor st.2 st.1 else st.2)
def mul8 (a b : Nat) : Nat :=
  (((List.range 3).foldl (fun st i => mul8step st (b.testBit i)) (a,0))).2
def mul6 (a b : Nat) : Nat :=
  let x := a % 8
  let y := a / 8
  let u := b % 8
  let v := b / 8
  let p := mul8 x u
  let q := mul8 y v
  let r := mul8 (xor x y) (xor u v)
  xor p q + 8 * xor r p

def inv3 (a : Nat) : Nat :=
  (List.range 8).foldl (fun z b => if mul8 a b = 1 then b else z) 0

def features (a : Nat) : Nat :=
  let x := a % 8
  let y := a / 8
  let n := xor (xor (mul8 x x) (mul8 y y)) (mul8 x y)
  a + 64 * n + 512 * inv3 n

def dot (a b n : Nat) : Bool :=
  (List.range n).foldl (fun z i => Bool.xor z (a.testBit i && b.testBit i)) false

def pairs : List (Nat × Nat) :=
  [(8,577),(1168,2336),(3468,1181),(1790,2334),(38,4086),
   (3947,1955),(963,2835),(3205,1095),(3,3933),(2260,2837)]
def coeffs : List Nat := [3340407,2947173,2859848,16305,409210,502221]
def extendedFeatures (a : Nat) : Nat :=
  let f := features a
  ((pairs.zipIdx).foldl (fun z p => if dot p.1.1 f 12 && dot p.1.2 f 12 then z + 2^(12+p.2) else z) f)
def restrictedInv (a : Nat) : Nat :=
  let f := extendedFeatures a
  ((coeffs.zipIdx).foldl (fun z p => if dot p.1 f 22 then z + 2^p.2 else z) 0)

theorem zero_extended : restrictedInv 0 = 0 := by decide
theorem all_nonzero_inverse : ((List.range 63).all (fun a => mul6 (a+1) (restrictedInv (a+1)) == 1)) = true := by decide

theorem cache_paid : (64 : Nat) + 10 = 74 := by decide
theorem workspace_bound : (12 : Nat) + 12 + 12 + 12 + 7 + 840 = 895 := by decide
theorem expected_parent : 2 * (2709390 : Nat) + 201832 = 5620612 := by decide
theorem expected_candidate : 2 * (2699450 : Nat) + 201832 = 5600732 := by decide
theorem full_saving : (5620612 : Nat) - 5600732 = 2 * 9940 := by decide
#print axioms retained_dependency
#print axioms phase_repay
#print axioms guarded_repay
#print axioms zero_extended
#print axioms all_nonzero_inverse
#print axioms cache_paid
#print axioms workspace_bound
#print axioms expected_parent
#print axioms expected_candidate
#print axioms full_saving
end PartialRetain
