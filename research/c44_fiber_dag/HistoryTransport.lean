import Std

/- Differential transfer rules for injecting an old CCX activation into an
   independent output and carrying its displacement through later gates. -/
namespace C44.HistoryTransport

/-- Fanout conjugation on a dirty pivot obtains one broadcast of a CCX
    activation without recomputing it. -/
theorem broadcast (out pivot product : Bool) :
    Bool.xor (Bool.xor out pivot) (Bool.xor pivot product) =
      Bool.xor out product := by
  cases out <;> cases pivot <;> cases product <;> decide

/-- An affine CNOT transports a displacement linearly. -/
theorem cx (control target dc dt : Bool) :
    Bool.xor (Bool.xor target dt) (Bool.xor control dc) =
      Bool.xor (Bool.xor target control) (Bool.xor dt dc) := by
  cases control <;> cases target <;> cases dc <;> cases dt <;> decide

/-- All Boolean terms of the directional derivative, including the product
    of the two control displacements. -/
def derivative (a b da db : Bool) : Bool :=
  Bool.xor (Bool.xor (a && db) (b && da)) (da && db)

theorem ccx (a b target da db dt : Bool) :
    Bool.xor (Bool.xor target dt) (Bool.xor a da && Bool.xor b db) =
      Bool.xor (Bool.xor target (a && b)) (Bool.xor dt (derivative a b da db)) := by
  cases a <;> cases b <;> cases target <;> cases da <;> cases db <;> cases dt <;> decide

theorem stable_controls (a b : Bool) : derivative a b false false = false := by
  cases a <;> cases b <;> decide

/-- The common control shear changes the product exactly on equal controls
    selected by the source. -/
theorem common_shear (a b s : Bool) :
    Bool.xor (a && b) (Bool.xor a s && Bool.xor b s) =
      (s && !(Bool.xor a b)) := by
  cases a <;> cases b <;> cases s <;> decide

/-- Outside the admissible group, it suffices that the source is off or the
    two controls differ. This allows a nonlocal source to induce a group-local patch. -/
theorem common_shear_group {A G : Type} (p q source : A → Bool) (group : A → G)
    (g : G) (support : ∀ x, source x = true → p x = q x → group x = g)
    (x : A) (outside : group x ≠ g) :
    (Bool.xor (p x) (source x) && Bool.xor (q x) (source x)) = (p x && q x) := by
  cases hp : p x <;> cases hq : q x <;> cases hs : source x <;>
    first | rfl | exact False.elim (outside (support x hs (hp.trans hq.symm)))

/-- If the measured wire's value changes by d, its HMR sign changes by md.
    Any available phase realization of md can cancel this difference. -/
theorem hmr (m x d : Bool) :
    Bool.xor (m && Bool.xor x d) (m && d) = (m && x) := by
  cases m <;> cases x <;> cases d <;> decide

/-- General composition for a varying displacement at every instruction.
    emit k and parent k can themselves be multi-gate blocks. -/
def scan {S : Type} (step : Nat → S → S) : Nat → S → S
  | 0, s => s
  | n+1, s => step n (scan step n s)

theorem transported {S : Type} (parent emit delta : Nat → S → S)
    (h : ∀ k s, emit k (delta k s) = delta (k+1) (parent k s))
    (n : Nat) (s : S) :
    scan emit n (delta 0 s) = delta n (scan parent n s) := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [scan, ih, h]

end C44.HistoryTransport

#print axioms C44.HistoryTransport.broadcast
#print axioms C44.HistoryTransport.cx
#print axioms C44.HistoryTransport.ccx
#print axioms C44.HistoryTransport.stable_controls
#print axioms C44.HistoryTransport.common_shear
#print axioms C44.HistoryTransport.common_shear_group
#print axioms C44.HistoryTransport.hmr
#print axioms C44.HistoryTransport.transported
