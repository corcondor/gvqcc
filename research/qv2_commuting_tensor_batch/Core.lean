import Std
set_option autoImplicit false
namespace QV2TensorBatch
abbrev Poly := List Nat
abbrev Gate := Nat × Nat × Nat × Nat
def toggle (m : Nat) : Poly → Poly
  | [] => [m]
  | h :: t => if m < h then m :: h :: t else if m = h then t else h :: toggle m t
def add (a b : Poly) : Poly := b.foldl (fun p m => toggle m p) a
def mul (a b : Poly) : Poly :=
  a.foldl (fun p u => b.foldl (fun p v => toggle (u ||| v) p) p) []
def get (s : List Poly) (i : Nat) : Poly := s[i]?.getD []
def put (s : List Poly) (i : Nat) (p : Poly) : List Poly := s.set i p
def step (s : List Poly) (g : Gate) : List Poly :=
  let (op, a, b, t) := g
  if op = 17 then put s a (add (get s a) [0])
  else if op = 33 then put s b (add (get s b) (get s a))
  else if op = 34 then put (put s a (get s b)) b (get s a)
  else if op = 49 then put s t (add (get s t) (mul (get s a) (get s b)))
  else s
def run (n : Nat) (gs : List Gate) : List Poly :=
  gs.foldl step ((List.range n).map (fun i => [2^i]))
def bx (a b : Bool) : Bool := Bool.xor a b
theorem common_line (h a b : Bool) : bx (h && a) (h && b) = (h && bx a b) := by
  cases h <;> cases a <;> cases b <;> decide
theorem affine_shear (a b : Bool) : (a && bx a b) = bx a (a && b) := by
  cases a <;> cases b <;> decide
theorem target_fanout (a b t u : Bool) :
    let p := a && b
    let u₀ := bx u t
    let t₁ := bx t p
    (t₁, bx u₀ t₁) = (bx t p, bx u p) := by
  cases a <;> cases b <;> cases t <;> cases u <;> decide
theorem coefficient_xor (x y z w : Bool) :
    bx (bx x y) (bx z w) = bx (bx x z) (bx y w) := by
  cases x <;> cases y <;> cases z <;> cases w <;> decide
theorem resource_delta : (24 : Nat) + 24 = 12 + 12 + 24 := by decide
#print axioms common_line
#print axioms affine_shear
#print axioms target_fanout
#print axioms coefficient_xor
#print axioms resource_delta
