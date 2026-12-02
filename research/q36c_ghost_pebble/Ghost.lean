import Std
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace GhostPebble

def has (s i : Nat) : Bool := (s / (2^i)) % 2 == 1
def toggle (s i : Nat) : Nat := Nat.xor s (2^i)
def present (s i : Nat) : Bool := decide (i <= 1) || has s i
def deps (s i : Nat) : Bool :=
  present s (i-1) && present s (i-2)
def weight (n s : Nat) : Nat :=
  (List.range (n+1)).foldl (fun a i => if has s i then a+i+1 else a) 0
def payable (n s d : Nat) : Nat :=
  (List.range (n+1)).foldl
    (fun a i => if has d i && (has s i || deps s i) then a+2^i else a) 0
structure State where
  live : Nat
  debt : Nat
  applied : Nat
  cost : Nat
  peak : Nat

-- 0=compute, 1=overwrite, 2=undo, 3=measure, 4=apply.
-- The third component is the exact set of measurement debts paid at this transition.
def transition (n cap : Nat) (s : State) (tr : Nat × Nat × Nat) : Option State := do
  let (op,i,p) := tr
  if decide (i < 2) || decide (n < i) then none else
    let v : Option (Nat × Nat × Nat × Nat) :=
      if op == 0 then
        if deps s.live i && !(has s.live i) then
          some (toggle s.live i,s.debt,s.applied,i+1) else none
      else if op == 1 then
        if decide (i >= 4) && has s.live (i-1) && has s.live (i-2) && !(has s.live i) then
          some (toggle (toggle s.live (i-2)) i,s.debt,s.applied,i+1) else none
      else if op == 2 then
        if decide (i >= 4) && has s.live (i-1) && has s.live i && !(has s.live (i-2)) then
          some (toggle (toggle s.live i) (i-2),s.debt,s.applied,i+1) else none
      else if op == 3 then
        if has s.live i && !(has s.debt i) then
          some (toggle s.live i,toggle s.debt i,s.applied,0) else none
      else if op == 4 then
        if (i == n || i == n-1) && has s.live i && !(has s.applied (n-i)) then
          some (s.live,s.debt,toggle s.applied (n-i),0) else none
      else none
    let (l,d,a,c) ← v
    let w := weight n l
    let p' := payable n l d
    if p' == p && decide (w <= cap) then
      some ⟨l,Nat.xor d p',a,s.cost+c,max s.peak w⟩
    else none

def run (n cap : Nat) (xs : List (Nat × Nat × Nat)) : Option State :=
  xs.foldl (fun s tr => s.bind (fun a => transition n cap a tr)) (some ⟨0,0,0,0,0⟩)
def check (n cap cost : Nat) (xs : List (Nat × Nat × Nat)) : Bool :=
  match run n cap xs with
  | none => false
  | some s => s.live == 0 && s.debt == 0 && s.applied == 3 &&
       s.cost == cost && s.peak == cap

def p40a : List (Nat × Nat × Nat) :=
 [(0,2,0),(0,3,0),(1,4,0),(0,5,0),(1,6,0),(1,7,0),(0,8,0),(0,9,0),(1,10,0),(4,10,0),(3,10,0),(4,9,0),(0,8,1024),(3,9,512),(3,8,256),(3,7,0),(0,2,0),(0,4,0),(0,5,128),(3,6,64),(3,5,32),(3,4,16),(3,3,8),(3,2,4)]
def p40b : List (Nat × Nat × Nat) :=
 [(0,2,0),(0,3,0),(0,4,0),(1,5,0),(0,6,0),(0,7,0),(0,8,0),(1,9,0),(4,9,0),(3,9,0),(4,8,0),(0,7,512),(3,8,256),(3,7,128),(3,6,64),(3,5,0),(0,3,32),(3,4,16),(3,3,8),(3,2,4)]
def p36a : List (Nat × Nat × Nat) :=
 [(0,2,0),(0,3,0),(1,4,0),(1,5,0),(1,6,0),(1,7,0),(0,8,0),(0,9,0),(1,10,0),(4,10,0),(3,10,0),(4,9,0),(0,8,1024),(3,9,512),(3,8,256),(3,7,0),(0,2,0),(0,3,0),(0,4,0),(0,5,128),(3,6,64),(3,5,32),(3,4,16),(3,3,8),(3,2,4)]
def p36b : List (Nat × Nat × Nat) :=
 [(0,2,0),(0,3,0),(1,4,0),(0,5,0),(0,6,0),(1,7,0),(1,8,0),(0,9,0),(4,9,0),(3,9,512),(4,8,0),(3,8,0),(0,5,0),(0,6,256),(3,7,128),(3,6,64),(3,5,32),(3,4,0),(0,2,16),(3,3,8),(3,2,4)]

theorem plan40a : check 10 40 86 p40a = true := by decide
theorem plan40b : check 9 40 64 p40b = true := by decide
theorem plan36a : check 10 36 90 p36a = true := by decide
theorem plan36b : check 9 36 68 p36b = true := by decide

def x (a b : Bool) : Bool := Bool.xor a b
def a (u v : Bool) : Bool := Bool.and u v
theorem phase_linear (m p q : Bool) : a m (x p q) = x (a m p) (a m q) := by
  cases m <;> cases p <;> cases q <;> decide
theorem phase_debt_repay (s m p q r : Bool) :
  x (x (x s (a m (x (a p q) r))) (a (a m p) q)) (a m r) = s := by
  cases s <;> cases m <;> cases p <;> cases q <;> cases r <;> decide
theorem phase_debt_recomputed (s m p : Bool) :
  x (x s (a m p)) (a m p) = s := by
  cases s <;> cases m <;> cases p <;> decide

def gmul : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, u, v =>
    Nat.xor (if v % 2 = 1 then u else 0)
      (gmul n (if u < 2048 then u*2 else Nat.xor (u*2) 4179) (v/2))
def fmul (u v : Nat) := gmul 12 u v
def xp (i : Nat) : Nat := (List.range i).foldl (fun v _ => fmul v 2) 1
theorem hankel144 :
  (List.range 12).all (fun i => (List.range 12).all
    (fun j => fmul (2^i) (2^j) == xp (i+j))) = true := by decide
theorem costs : (86 + 64 + 130 : Nat)*42 = 11760 ∧
  (90 + 68 + 130 : Nat)*42 = 12096 ∧ (115+130+115 : Nat)*42 = 15120 ∧
  (295 : Nat)*42 = 12390 := by decide

#print axioms plan40a
#print axioms plan40b
#print axioms plan36a
#print axioms plan36b
#print axioms phase_linear
#print axioms phase_debt_repay
#print axioms phase_debt_recomputed
#print axioms hankel144
#print axioms costs
end GhostPebble
