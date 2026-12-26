import NCV.Weights
import Mathlib.Tactic.Ring

/-! A finite coefficient table for cyclic sign sums. Evaluation is defined without
any graph notions, and the recurrence is justified separately, in NCV.Evaluate. -/
namespace NCV.Tour
abbrev Row := ℤ × List ℤ
abbrev Poly := List Row

def addV : List ℤ → List ℤ → List ℤ
  | [], t => t
  | s, [] => s
  | x::xs, y::ys => (x+y)::addV xs ys

def addP : Poly → Poly → Poly
  | [], t => t
  | s, [] => s
  | (a,v)::xs, (b,w)::ys => (a+b,addV v w)::addP xs ys

def scale (r : ℤ) (p : Poly) : Poly := p.map fun (x,v) => (r*x,v.map (r*·))

def unitV : ℕ → List ℤ
  | 0 => [1]
  | k+1 => 0 :: unitV k

def dot (f : ℕ → ℤ) : List ℤ → ℤ
  | [] => 0
  | x::xs => x*f 0 + dot (fun i => f (i+1)) xs

def base (n j m : ℕ) : ℤ :=
  if m ≤ j then (Nat.choose (n-m) (j-m) : ℤ) * (j-1).factorial else 0

def eval : Poly → ℕ → ℕ → ℤ
  | [], _, _ => 0
  | _::_, _, 0 => 0
  | (x,v)::xs, n, j+1 => (if j = 0 then x else 0) + dot (base n (j+1)) v + eval xs (n-1) j

@[simp] lemma dot_unit (f : ℕ → ℤ) (m : ℕ) : dot f (unitV m) = f m := by
  induction m generalizing f with
  | zero => simp [dot,unitV]
  | succ m ih => simp [dot, unitV, ih]

lemma dot_add (f : ℕ → ℤ) (x y : List ℤ) : dot f (addV x y) = dot f x + dot f y := by
  induction x generalizing y f with
  | nil => simp [addV,dot]
  | cons a u ih =>
    cases y with
    | nil => simp [addV,dot]
    | cons b v => simp only [dot,addV,ih]; ring

lemma dot_scale (f : ℕ → ℤ) (x : List ℤ) (r : ℤ) :
    dot f (x.map (r*·)) = r * dot f x := by
  induction x generalizing f with
  | nil => simp [dot]
  | cons a u ih => simp only [List.map_cons,dot,ih]; ring

@[simp] lemma eval_zero (p : Poly) (n : ℕ) : eval p n 0 = 0 := by cases p <;> rfl

lemma eval_add (x y : Poly) (n j : ℕ) : eval (addP x y) n j = eval x n j + eval y n j := by
  induction x generalizing y n j with
  | nil => simp [addP,eval]
  | cons a u ih =>
    rcases a with ⟨a,v⟩
    rcases y with _ | ⟨⟨b,w⟩,y⟩
    · simp [addP,eval]
    cases j with
    | zero => simp
    | succ j => simp only [addP,eval,dot_add,ih]; split <;> ring

lemma eval_scale (r : ℤ) (p : Poly) (n j : ℕ) : eval (scale r p) n j = r * eval p n j := by
  induction p generalizing n j with
  | nil => simp [scale,eval]
  | cons a p ih =>
    rcases a with ⟨a,v⟩
    cases j with
    | zero => simp
    | succ j =>
      rw [show scale r ((a,v)::p) = (r*a,v.map (r*·))::scale r p by rfl]
      simp only [eval, dot_scale, ih]; split <;> ring

/-- Contraction of a→b deletes arcs incompatible with this choice. -/
def adjust (a b : ℕ) (e : Arc) : Option Arc :=
  if e.1 = a ∨ e.2 = b then none else some (e.1, if e.2 = a then b else e.2)

def scalar (a b : ℕ) (g : List Arc) : ℤ :=
  (g.map fun e => if e = (a,b) then (-1 : ℤ) else 1).prod

def loopTerm (a : ℕ) (M : Finset ℕ) (g : List Arc) : ℤ :=
  if M ⊆ ({a} : Finset ℕ) then -2 * scalar a a g else 0

def poly : ℕ → Finset ℕ → List Arc → Poly
  | 0, M, _ => [(0,unitV M.card)]
  | _+1, M, [] => [(0,unitV M.card)]
  | k+1, M, (a,b)::g =>
    addP (poly k M g) (if a = b then [(loopTerm a M g,[])] else
      (0,[]) :: scale (-2 * scalar a b g)
        (poly k (insert b (M.erase a)) (g.filterMap (adjust a b))))

def expansion (g : List Arc) : Poly := poly (arcs g).length ∅ (arcs g)
end NCV.Tour
