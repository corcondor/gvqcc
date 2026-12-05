import Std

set_option maxRecDepth 100000
set_option maxHeartbeats 0

namespace Loan

-- The replacement is evaluated in the same outer classical scope.
theorem complement_guard (active flag old : Bool) :
    (active && (if active then true ^^ flag else old)) = (active && !flag) := by
  cases active <;> cases flag <;> cases old <;> rfl

theorem clean_coordinate (a b : Bool) (h : a = b) : a ^^ b = false := by
  subst b
  cases a <;> rfl

theorem row_addition (a b x y : Bool) :
    ((a ^^ b) && x) ^^ ((a ^^ b) && y) =
    ((a && x) ^^ (a && y)) ^^ ((b && x) ^^ (b && y)) := by
  cases a <;> cases b <;> cases x <;> cases y <;> rfl

theorem transpose_repay (coin original debt : Bool) :
    (coin && (original ^^ debt)) ^^ (coin && debt) = (coin && original) := by
  cases coin <;> cases original <;> cases debt <;> rfl

theorem two_debts (c d a b u v : Bool) :
    (((c && (a ^^ u)) ^^ (d && (b ^^ v))) ^^ (c && u)) ^^ (d && v) =
    (c && a) ^^ (d && b) := by
  cases c <;> cases d <;> cases a <;> cases b <;> cases u <;> cases v <;> rfl

#print axioms complement_guard
#print axioms clean_coordinate
#print axioms row_addition
#print axioms transpose_repay
#print axioms two_debts

-- Concrete symbolic interpreter for the actual prefix-forest phase macros.
-- A nonzero Nat is a positive literal monomial (bit mask); 0 denotes the
-- zero wire. Input coordinates denote the complemented raw input bits.
-- Guards use empty conjunction = 0 mask; HMR outcomes are fresh formal bits.
structure Gate where
  op : Nat
  a : Nat
  b : Nat
  t : Nat
  deriving Inhabited

structure St where
  q : Array Nat
  phase : List Nat := []
  guard : Nat := 0
  stack : List (Nat × Array Nat) := []
  coins : Array Nat := Array.replicate 8 0
  next : Nat := 0
  paid : Nat := 0
  ok : Bool := true

def product (a b : Nat) : Nat :=
  if a == 0 || b == 0 then 0 else a ||| b

def addPhase (s : St) (a : Nat) : St :=
  if a == 0 then s else
    let m := a ||| s.guard
    {s with phase := if s.phase.contains m then s.phase.erase m else m :: s.phase}

def charge (s : St) : St :=
  {s with paid := s.paid + 65536 / (2 ^ s.stack.length)}

def step (s : St) (g : Gate) : St :=
  match g.op with
  | 49 =>
    let v := product s.q[g.a]! s.q[g.b]!
    let z := charge s
    {z with q := s.q.set! g.t v, ok := s.ok && s.q[g.t]! == 0 && v != 0}
  | 32 => addPhase s (product s.q[g.a]! s.q[g.b]!)
  | 48 => addPhase (charge s) (product (product s.q[g.a]! s.q[g.b]!) s.q[g.t]!)
  | 80 =>
    let c := 1 <<< (22+s.next)
    let z := addPhase s (product s.q[g.a]! c)
    { z with
      q := s.q.set! g.a 0
      coins := s.coins.set! g.b c
      next := s.next+1
      ok := s.ok && (s.q[g.a]! != 0) && decide (g.a >= 22) }
  | 129 =>
    let c := s.coins[g.a]!
    { s with
      guard := s.guard ||| c
      stack := (s.guard,s.q)::s.stack
      ok := s.ok && (c != 0) && ((s.guard &&& c) == 0) }
  | 1 =>
    match s.stack with
    | [] => {s with ok := false}
    | (p,q)::ss => {s with guard := p, stack := ss, ok := s.ok && s.q == q}
  | _ => {s with ok := false}

def check (scratch : Nat) (gs : List Gate) (paidTwice hmr : Nat) : Bool :=
  let q := ((List.range 22).map (fun i => 1 <<< i) ++ List.replicate scratch 0).toArray
  let s : St := {q := q}
  let z := gs.foldl step s
  z.ok && z.stack.isEmpty && z.guard == 0 && z.q == q &&
    z.phase == [(1 <<< 22)-1] && z.paid == paidTwice*32768 && z.next == hmr

end Loan
