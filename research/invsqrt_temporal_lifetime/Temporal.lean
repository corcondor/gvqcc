import Std
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace TemporalLifetime
def bit (x i : Nat) : Bool := x / (2^i) % 2 == 1
def toggle (x i : Nat) (g : Bool) : Nat :=
  if g then (if bit x i then x - 2^i else x + 2^i) else x
abbrev Gate := Nat × Nat × Nat × Nat
abbrev State := Nat × Bool × List Bool
def step (coins : Nat) (s : State) (op : Gate) : State :=
  let (q,p,rs) := s
  let (k,a,b,c) := op
  match k with
  | 0 => (toggle q a true,p,rs)
  | 1 => (toggle q b (bit q a),p,rs)
  | 2 => (toggle q c (bit q a && bit q b),p,rs)
  | 3 => (q,p,bit q a :: rs)
  | 4 => (toggle q a (bit q a),Bool.xor p (bit q a && bit coins b),rs)
  | 5 => (q,Bool.xor p (bit q a && bit q b && bit coins c),rs)
  | 6 =>
    let g := Bool.xor (bit q a) (bit q b)
    (toggle (toggle q a g) b g,p,rs)
  | _ => s
def old : List Gate := [(2,32,33,19),(2,19,21,18),(1,19,18,0),(1,33,18,0),(4,19,9,0),(5,32,33,9),(1,28,20,0),(2,20,34,19),(1,28,20,0),(1,19,18,0),(2,28,18,19),(0,19,0,0),(3,19,0,0),(0,19,0,0),(1,26,18,0),(1,34,18,0),(2,20,18,19),(1,34,18,0),(1,26,18,0),(1,19,18,0),(0,18,0,0),(3,18,0,0),(0,18,0,0),(1,19,18,0),(4,19,7,0),(1,28,20,0),(5,20,18,7),(1,28,20,0),(5,28,34,7),(5,20,26,7),(4,18,8,0),(1,28,20,0),(5,20,34,8),(1,28,20,0),(2,32,33,19)]
def new : List Gate := [(2,32,33,18),(2,18,21,19),(1,18,19,0),(1,33,19,0),(1,28,20,0),(2,20,34,36),(1,28,20,0),(1,36,19,0),(2,28,19,36),(0,36,0,0),(3,36,0,0),(0,36,0,0),(1,26,19,0),(1,34,19,0),(2,20,19,36),(1,34,19,0),(1,26,19,0),(1,36,19,0),(0,19,0,0),(3,19,0,0),(0,19,0,0),(1,36,19,0),(4,36,7,0),(1,28,20,0),(5,20,19,7),(1,28,20,0),(5,28,34,7),(5,20,26,7),(4,19,8,0),(1,28,20,0),(5,20,34,8),(1,28,20,0),(6,18,19,0)]
def initial (x : Nat) : State :=
  (([20,21,26,28,32,33,34].zipIdx).foldl
    (fun q z => toggle q z.1 (bit x z.2)) 0,false,[])
def replay (x : Nat) (ops : List Gate) : State :=
  ops.foldl (step x) (initial x)
-- Exhaust every seven-bit arbitrary boundary and three independent measurement coins.
theorem concrete_local_patch :
  (List.range 1024).all (fun x => replay x old == replay x new) = true := by decide
theorem hmr_debt (a b m : Bool) :
    Bool.xor (m && (a && b)) (m && a && b) = false := by
  cases a <;> cases b <;> cases m <;> decide
#print axioms concrete_local_patch
#print axioms hmr_debt
end TemporalLifetime
