import Std
namespace DirtyPivotFrame

def bx (a b : Bool) : Bool := Bool.xor a b

-- A borrowed pivot can be arbitrary; the delta walk restores its original value.
theorem pivot_step (p u v : Bool) :
    bx (bx p u) (bx u v) = bx p v := by
  cases p <;> cases u <;> cases v <;> decide

theorem pivot_restore (p u : Bool) :
    bx (bx p u) u = p := by
  cases p <;> cases u <;> decide

theorem pair_fanout (p x t : Bool) :
    (bx (bx p x) x, bx t (bx p x)) =
    (p, bx (bx t p) x) := by
  cases p <;> cases x <;> cases t <;> decide

theorem dirty_targets (p x t u : Bool) :
    (bx (bx p x) x, bx t (bx p x), bx u (bx p x)) =
    (p, bx (bx t p) x, bx (bx u p) x) := by
  cases p <;> cases x <;> cases t <;> cases u <;> decide

theorem xor_assoc (a b c : Bool) :
    bx (bx a b) c = bx a (bx b c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem xor_comm (a b : Bool) : bx a b = bx b a := by
  cases a <;> cases b <;> decide

theorem zero_right (a : Bool) : bx a false = a := by
  cases a <;> decide

-- Each entry specifies the new parity (excluding the borrowed pivot)
-- and whether a particular arbitrary target belongs to its fanout.
def ideal (p t : Bool) : List (Bool × Bool) → Bool
  | [] => t
  | (v,hit)::xs => ideal p (if hit then bx t (bx p v) else t) xs

def walk (cur u t : Bool) : List (Bool × Bool) → Bool × Bool
  | [] => (bx cur u, t)
  | (v,hit)::xs =>
    let nxt := bx cur (bx u v)
    walk nxt v (if hit then bx t nxt else t) xs

theorem walk_invariant (xs : List (Bool × Bool)) (p u t : Bool) :
    walk (bx p u) u t xs = (p, ideal p t xs) := by
  induction xs generalizing u t with
  | nil => simp [walk, ideal, pivot_restore]
  | cons entry rest ih =>
    rcases entry with ⟨v, hit⟩
    simp only [walk, ideal, pivot_step]
    exact ih v (if hit then bx t (bx p v) else t)

theorem walk_from_dirty (xs : List (Bool × Bool)) (p t : Bool) :
    walk p false t xs = (p, ideal p t xs) := by
  simpa only [zero_right] using walk_invariant xs p false t

-- A measurement, classical guard, phase, or nonlinear continuation observes
-- the same boundary state when the local affine maps are equal.
theorem continuation_preserved {S T : Type} (f g : S → S) (k : S → T)
    (h : ∀ s, f s = g s) (s : S) : k (f s) = k (g s) := by
  rw [h s]

theorem shared_product (a b t : Bool) :
    bx (bx t (a && b)) (a && b) = t := pivot_restore t (a && b)

theorem same_guard (g t a b : Bool) :
    (if g then bx t (bx a b) else t) =
    (if g then bx (bx t a) b else t) := by
  cases g <;> cases t <;> cases a <;> cases b <;> decide

#print axioms pivot_step
#print axioms pivot_restore
#print axioms pair_fanout
#print axioms dirty_targets
#print axioms xor_assoc
#print axioms xor_comm
#print axioms zero_right
#print axioms walk_invariant
#print axioms walk_from_dirty
#print axioms continuation_preserved
#print axioms shared_product
#print axioms same_guard
end DirtyPivotFrame
