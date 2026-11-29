import Std

namespace GVQCC.Compact38

structure Pick (A : Type) where
  support : Nat
  slope : A

def eager {A B : Type} (f : A → B) (s : Pick A × B) (q : Pick A) :
    Pick A × B :=
  if q.support > s.1.support then (q, f q.slope) else s

def delayed {A : Type} (s : Pick A × Bool) (q : Pick A) : Pick A × Bool :=
  if q.support > s.1.support then (q, true) else s

def finish {A B : Type} (f : A → B) (base : B) (s : Pick A × Bool) :
    Pick A × B :=
  (s.1, if s.2 then f s.1.slope else base)

/-- At a fixed anchor, the intercept is a function of the winning slope.
    Reconstructing it after each admission or after the full search agrees. -/
theorem step_finish {A B : Type} (f : A → B) (base : B)
    (s : Pick A × Bool) (q : Pick A) :
    finish f base (delayed s q) = eager f (finish f base s) q := by
  by_cases h : q.support > s.1.support <;> simp [finish, delayed, eager, h]

theorem fold_finish {A B : Type} (f : A → B) (base : B)
    (s : Pick A × Bool) (qs : List (Pick A)) :
    finish f base (qs.foldl delayed s) =
      qs.foldl (eager f) (finish f base s) := by
  induction qs generalizing s with
  | nil => rfl
  | cons q qs ih =>
    simp only [List.foldl_cons]
    rw [ih, step_finish]

theorem carry_step (a c : Bool) :
    (c && !(a ^^ c)) = (a && c) := by
  cases a <;> cases c <;> rfl

/-- Pullback of a linear form through a reversible source basis XOR. -/
theorem source_shear (r s x y : Bool) :
    ((r && x) ^^ (s && y)) =
    (((r ^^ s) && x) ^^ (s && (y ^^ x))) := by
  cases r <;> cases s <;> cases x <;> cases y <;> rfl

/-- Conjugate a dirty target by a row XOR before and after the scatter. -/
theorem target_shear (a b u v : Bool) :
    (((b ^^ a) ^^ (v ^^ u)) ^^ (a ^^ u)) = (b ^^ v) := by
  cases a <;> cases b <;> cases u <;> cases v <;> rfl

theorem exchange_commuting_adds (t a b : Bool) :
    ((t ^^ a) ^^ b) = ((t ^^ b) ^^ a) := by
  cases t <;> cases a <;> cases b <;> rfl

theorem zero_padding_min (a : Nat) : min 0 a = 0 := by simp
theorem zero_padding_max (a : Nat) : max a 0 = a := by simp

theorem chart_saving : 2 * (8228 - 5877) = (4702 : Nat) := by decide
theorem op_saving : 979513005 - 945684974 = (33828031 : Nat) := by decide

#print axioms step_finish
#print axioms fold_finish
#print axioms carry_step
#print axioms source_shear
#print axioms target_shear
#print axioms exchange_commuting_adds
#print axioms zero_padding_min
#print axioms zero_padding_max
#print axioms chart_saving
#print axioms op_saving
end GVQCC.Compact38
