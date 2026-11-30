import Std
set_option warningAsError true
namespace TemporalChem

abbrev Wire := Nat → Bool

private theorem chooseTrue {α : Type} {p : Prop} [Decidable p]
    (h : p) {a b : α} : (if p then a else b) = a := by
  split
  · rfl
  · contradiction

private theorem chooseFalse {α : Type} {p : Prop} [Decidable p]
    (h : ¬ p) {a b : α} : (if p then a else b) = b := by
  split
  · contradiction
  · rfl

def xorAt (s : Wire) (t : Nat) (v : Bool) : Wire :=
  fun i => if i = t then s i ^^ v else s i

def setAt (s : Wire) (t : Nat) (v : Bool) : Wire :=
  fun i => if i = t then v else s i

def toggle (t : Nat) (f : Wire → Bool) (s : Wire) : Wire :=
  xorAt s t (f s)

theorem xor_swap (x p q : Bool) :
    ((x ^^ p) ^^ q) = ((x ^^ q) ^^ p) := by
  cases x <;> cases p <;> cases q <;> decide

theorem read_other (s : Wire) (t i : Nat) (v : Bool) (h : i ≠ t) :
    xorAt s t v i = s i := by simp [xorAt,h]

theorem xorAt_commute (s : Wire) (t u : Nat) (p q : Bool) :
    xorAt (xorAt s u q) t p = xorAt (xorAt s t p) u q := by
  funext i
  by_cases ht : i = t <;> by_cases hu : i = u
  · simp only [xorAt, chooseTrue ht, chooseTrue hu]
    exact xor_swap (s i) q p
  · simp only [xorAt, chooseTrue ht, chooseFalse hu]
  · simp only [xorAt, chooseFalse ht, chooseTrue hu]
  · simp only [xorAt, chooseFalse ht, chooseFalse hu]

/-- Sufficient commutation rule: each control remains invariant under the
    other gate, including the case of a shared XOR-write target. -/
theorem toggle_commute (s : Wire) (t u : Nat) (p q : Wire → Bool)
    (hp : ∀ x, p (toggle u q x) = p x)
    (hq : ∀ x, q (toggle t p x) = q x) :
    toggle t p (toggle u q s) = toggle u q (toggle t p s) := by
  change xorAt (toggle u q s) t (p (toggle u q s)) =
    xorAt (toggle t p s) u (q (toggle t p s))
  rw [hp s,hq s]
  exact xorAt_commute s t u (p s) (q s)

/-- Disjoint read/write is a sufficient condition for a CCX control to stay fixed. -/
theorem two_controls_stable (s : Wire) (t a b : Nat) (v : Bool)
    (ha : a ≠ t) (hb : b ≠ t) :
    (xorAt s t v a && xorAt s t v b) = (s a && s b) := by
  simp [xorAt,ha,hb]

theorem xorAt_cancel (s : Wire) (t : Nat) (v : Bool) :
    xorAt (xorAt s t v) t v = s := by
  funext i
  by_cases h : i = t
  · simp only [xorAt, chooseTrue h]
    have cancel (x y : Bool) : ((x ^^ y) ^^ y) = x := by
      cases x <;> cases y <;> decide
    exact cancel (s i) v
  · simp only [xorAt, chooseFalse h]

theorem reset_toggle_commute (s : Wire) (t u : Nat) (v m : Bool)
    (h : t ≠ u) :
    setAt (xorAt s u v) t m = xorAt (setAt s t m) u v := by
  funext i
  by_cases ht : i = t
  · have hu : i ≠ u := by intro eq; exact h (ht.symm.trans eq)
    simp only [setAt,xorAt,chooseTrue ht,chooseFalse hu]
  · by_cases hu : i = u
    · simp only [setAt,xorAt,chooseFalse ht,chooseTrue hu]
    · simp only [setAt,xorAt,chooseFalse ht,chooseFalse hu]

/-- Abstract phase-bearing state. W can include all classical guard registers. -/
def phaseGate {W : Type} (p : W → Bool) (s : W × Bool) : W × Bool :=
  (s.1,s.2 ^^ p s.1)

def lift {W : Type} (f : W → W) (s : W × Bool) : W × Bool :=
  (f s.1,s.2)

theorem phase_commute {W : Type} (p : W → Bool) (f : W → W)
    (h : ∀ x, p (f x) = p x) (s : W × Bool) :
    phaseGate p (lift f s) = lift f (phaseGate p s) := by
  simp [phaseGate,lift,h]

theorem phase_phase_commute {W : Type} (p q : W → Bool) (s : W × Bool) :
    phaseGate p (phaseGate q s) = phaseGate q (phaseGate p s) := by
  change (s.1,(s.2 ^^ q s.1) ^^ p s.1) =
    (s.1,(s.2 ^^ p s.1) ^^ q s.1)
  rw [xor_swap]

/-- Fixed coin HMR: phase contribution is the measured bit times the coin.
    Only a gate preserving the measured input and commuting with reset may cross it. -/
def hmr (s : Wire × Bool) (t : Nat) (coin : Bool) : Wire × Bool :=
  (setAt s.1 t false,s.2 ^^ (s.1 t && coin))

theorem fixed_coin_hmr_move (s : Wire × Bool) (t u : Nat) (v coin : Bool)
    (h : t ≠ u) :
    hmr (lift (fun x => xorAt x u v) s) t coin =
      lift (fun x => xorAt x u v) (hmr s t coin) := by
  simp only [hmr,lift]
  rw [reset_toggle_commute s.1 t u v false h,read_other s.1 u t v h]

theorem repay_product (m a b : Bool) :
    ((m && (a && b)) ^^ (m && a && b)) = false := by
  cases m <;> cases a <;> cases b <;> decide

/-- A dirty target may serve as a fanout pivot, without assuming that it is zero. -/
theorem dirty_fanout (x y p : Bool) :
    ((y ^^ x) ^^ (x ^^ p)) = (y ^^ p) := by
  cases x <;> cases y <;> cases p <;> decide

/-- Same sequence of HMR coin slots; independent adjacent exchanges lift to
    the full operation list. No claim that the parser itself is formally verified. -/
def run {S : Type} : List (S → S) → S → S
  | [], s => s
  | g :: gs, s => run gs (g s)

theorem run_append {S : Type} (a b : List (S → S)) (s : S) :
    run (a ++ b) s = run b (run a s) := by
  induction a generalizing s with
  | nil => rfl
  | cons g gs ih => simpa only [List.cons_append,run] using ih (g s)

theorem adjacent_exchange {S : Type} (pre post : List (S → S))
    (g h : S → S) (comm : ∀ s, h (g s) = g (h s)) (s : S) :
    run (pre ++ g :: h :: post) s = run (pre ++ h :: g :: post) s := by
  simp only [run_append,run]
  rw [comm]

theorem observed_cost :
    301970 < (302078 : Nat) ∧ 81040 < (109602 : Nat) ∧
    81040 < (132300 : Nat) ∧ 2 * 78016 = (156032 : Nat) := by decide

#print axioms xor_swap
#print axioms read_other
#print axioms xorAt_commute
#print axioms toggle_commute
#print axioms two_controls_stable
#print axioms xorAt_cancel
#print axioms reset_toggle_commute
#print axioms phase_commute
#print axioms phase_phase_commute
#print axioms fixed_coin_hmr_move
#print axioms repay_product
#print axioms dirty_fanout
#print axioms run_append
#print axioms adjacent_exchange
#print axioms observed_cost
end TemporalChem
