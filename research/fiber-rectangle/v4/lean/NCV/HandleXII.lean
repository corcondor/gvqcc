import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.DeriveFintype

/-!
# A ten-letter cubic and two four-strand rotations

`p` denotes `q` in `v12/ten.tex`; capitals are the mates of lower-case letters.
A list of output words represents an ℕ-linear combination by repeated occurrences.
We compute both open maps from the six terms of the tensor, before tracing their
composite. Each rotation can independently be replaced by the identity.
-/

namespace NCV.HandleXII

inductive Letter where
  | p | P | x | X | y | Y | u | U | v | V
  deriving DecidableEq, Fintype

open Letter

abbrev Word := List Letter

def dual : Letter → Letter
  | p => P | P => p | x => X | X => x | y => Y | Y => y
  | u => U | U => u | v => V | V => v

theorem dual_involutive : Function.Involutive dual := by
  intro a; cases a <;> rfl

private def orders (a b c : Letter) : List Word :=
  [[a,b,c], [a,c,b], [b,a,c], [b,c,a], [c,a,b], [c,b,a]]

/-- Distinct ordered triples of the cubic, including each constant triple once. -/
def triples : List Word :=
  orders p x Y ++ [[X,X,X], [y,y,y]] ++ orders P u V ++ [[U,U,U], [v,v,v]]

theorem triples_nodup : triples.Nodup := by decide +kernel

inductive Event where
  | vertex (inputs offset : ℕ)
  | rotate (enabled : Bool)

open Event

/-- Consume `j` consecutive letters at zero-based offset `s`. For every matching
triple keep its unpaired suffix, leaving both outside words unchanged. A rotation
acts on exactly four letters and moves the first to the end. -/
def step : Event → Word → List Word
  | vertex j s, w =>
    if j ≤ 3 ∧ s + j ≤ w.length then
      let expected := ((w.drop s).take j).map dual
      triples.filterMap fun t =>
        if t.take j = expected then some (w.take s ++ t.drop j ++ w.drop (s+j)) else none
    else []
  | rotate on, [a,b,c,d] => [if on then [b,c,d,a] else [a,b,c,d]]
  | rotate _, _ => []

/-- Apply events from left to right, summing over all intermediate words. -/
def run : List Event → Word → List Word
  | [], w => [w]
  | e :: es, w => (step e w).flatMap (run es)

theorem run_append (es fs : List Event) (w : Word) :
    run (es ++ fs) w = (run es w).flatMap (run fs) := by
  induction es generalizing w with
  | nil => simp [run]
  | cons e es ih => simp only [List.cons_append, run, List.flatMap_assoc, funext ih]

def C (r : Bool) : List Event :=
  [vertex 0 0, vertex 2 2, vertex 1 1, rotate r, vertex 2 1, vertex 2 1]

def D (r : Bool) : List Event :=
  [vertex 1 1, vertex 1 1, vertex 2 0, vertex 1 1, rotate r, vertex 3 1]

/-- Full one-letter input table, with and without the first rotation. -/
theorem C_action (r : Bool) (a : Letter) :
    run (C r) [a] = match r, a with
      | true, p => [[P,P], [P,P]]
      | true, P => [[p,p], [p,p]]
      | _, _ => [] := by
  revert r a
  decide +kernel

/-- Full two-letter input table, with and without the second rotation. -/
theorem D_action (r : Bool) (a b : Letter) :
    run (D r) [a,b] = match r, a, b with
      | true, P, P => [[p], [p]]
      | true, p, p => [[P], [P]]
      | _, _, _ => [] := by
  revert r a b
  decide +kernel

/-- Concatenating the two lists of events retains only the distinguished pair. -/
theorem DC_action (r t : Bool) (a : Letter) :
    run (C r ++ D t) [a] =
      if r && t then
        if a = p ∨ a = P then [[a], [a], [a], [a]] else []
      else [] := by
  rw [run_append, C_action]
  cases r <;> cases t <;> cases a <;> simp [D_action]

/-- Matrix in the one-letter basis, output index first. -/
def handle (r t : Bool) : Matrix Letter Letter ℕ := Matrix.of fun a b =>
  (run (C r ++ D t) [b]).count [a]

/-- Coordinate projection onto the span of `p` and `P`. -/
def projection : Matrix Letter Letter ℕ :=
  Matrix.diagonal fun a => if a = p ∨ a = P then 1 else 0

theorem handle_eq (r t : Bool) :
    handle r t = if r && t then (4 : ℕ) • projection else 0 := by
  apply Matrix.ext
  intro a b
  simp only [handle, Matrix.of_apply, DC_action]
  revert r t a b
  decide +kernel

theorem handle_trace (r t : Bool) :
    (handle r t).trace = if r && t then 8 else 0 := by
  rw [handle_eq]
  revert r t
  decide +kernel

end NCV.HandleXII
