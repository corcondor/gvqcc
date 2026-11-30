import Std
set_option warningAsError true
namespace SSATemporal

abbrev Store := Nat → Bool

def put (s : Store) (i : Nat) (v : Bool) : Store :=
  fun j => if j = i then v else s j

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

theorem read_written (s : Store) (i : Nat) (v : Bool) :
    put s i v i = v := by simp [put]

theorem read_other (s : Store) (i j : Nat) (v : Bool) (h : j ≠ i) :
    put s i v j = s j := by simp only [put, chooseFalse h]

theorem put_commute (s : Store) (i j : Nat) (a b : Bool) (h : i ≠ j) :
    put (put s i a) j b = put (put s j b) i a := by
  funext k
  by_cases hi : k = i
  · have hj : k ≠ j := by intro e; exact h (hi.symm.trans e)
    simp only [put, chooseTrue hi, chooseFalse hj]
  · by_cases hj : k = j
    · simp only [put, chooseFalse hi, chooseTrue hj]
    · simp only [put, chooseFalse hi, chooseFalse hj]

theorem xor_commute (p a b : Bool) :
    ((p ^^ a) ^^ b) = ((p ^^ b) ^^ a) := by
  cases p <;> cases a <;> cases b <;> decide

structure State where
  q : Store
  c : Store
  phase : Bool

/-- HMR with the random coin attached to the event, not to its list index. -/
def hmr (s : State) (q b : Nat) (m : Bool) : State :=
  ⟨put s.q q false, put s.c b m, s.phase ^^ (s.q q && m)⟩

theorem independent_hmr (s : State) (a b i j : Nat) (m n : Bool)
    (hq : a ≠ b) (hc : i ≠ j) :
    hmr (hmr s a i m) b j n = hmr (hmr s b j n) a i m := by
  change State.mk (put (put s.q a false) b false)
      (put (put s.c i m) j n)
      ((s.phase ^^ (s.q a && m)) ^^ (put s.q a false b && n)) =
    State.mk (put (put s.q b false) a false)
      (put (put s.c j n) i m)
      ((s.phase ^^ (s.q b && n)) ^^ (put s.q b false a && m))
  rw [put_commute s.q a b false false hq,
      put_commute s.c i j m n hc,
      read_other s.q a b false (Ne.symm hq),
      read_other s.q b a false hq,
      xor_commute s.phase (s.q a && m) (s.q b && n)]

def phaseGate (s : State) (v : Bool) (guard : Nat) : State :=
  ⟨s.q, s.c, s.phase ^^ (v && s.c guard)⟩

theorem renamed_guard (s t : State) (i j : Nat) (v : Bool)
    (hc : s.c i = t.c j) (hp : s.phase = t.phase) :
    (phaseGate s v i).phase = (phaseGate t v j).phase := by
  simp only [phaseGate,hc,hp]

theorem hmr_coin_swap (p : Bool × Bool) :
    (p.2,p.1).2 = p.1 ∧ (p.2,p.1).1 = p.2 := by
  constructor <;> rfl

theorem swap_involutive (p : Bool × Bool) :
    Prod.swap (Prod.swap p) = p := by cases p <;> rfl

/-- Physical register coloring need only preserve the current live SSA versions. -/
def agrees (live : Nat → Prop) (loc : Nat → Nat)
    (ssa phys : Store) : Prop :=
  ∀ v, live v → phys (loc v) = ssa v

theorem reuse_preserves_live (live : Nat → Prop) (loc : Nat → Nat)
    (ssa phys : Store) (new : Nat) (coin : Bool)
    (h : agrees live loc ssa phys)
    (hn : ∀ v, live v → v ≠ new)
    (hc : ∀ v, live v → loc v ≠ loc new) :
    agrees live loc (put ssa new coin) (put phys (loc new) coin) := by
  intro v hv
  rw [read_other phys (loc new) (loc v) coin (hc v hv),
      read_other ssa new v coin (hn v hv)]
  exact h v hv

theorem allocate_new (live : Nat → Prop) (loc : Nat → Nat)
    (ssa phys : Store) (new : Nat) (coin : Bool)
    (h : agrees live loc ssa phys)
    (hc : ∀ v, live v → v ≠ new → loc v ≠ loc new) :
    agrees (fun v => live v ∨ v = new) loc
      (put ssa new coin) (put phys (loc new) coin) := by
  intro v hv
  by_cases he : v = new
  · subst v
    rw [read_written,read_written]
  · have hl : live v := by
      cases hv with
      | inl h => exact h
      | inr h => exact False.elim (he h)
    rw [read_other phys (loc new) (loc v) coin (hc v hl he),
        read_other ssa new v coin he]
    exact h v hl

theorem read_live (live : Nat → Prop) (loc : Nat → Nat)
    (ssa phys : Store) (v : Nat) (x p : Bool)
    (h : agrees live loc ssa phys) (hv : live v) :
    (p ^^ (x && phys (loc v))) = (p ^^ (x && ssa v)) := by rw [h v hv]

/-- Causal critical path: the successor cannot start before either predecessor
    finishes. Independent of the heuristic used to find the schedule. -/
theorem critical_lower (a b d sa sb st : Nat)
    (ha : a ≤ sa) (hb : b ≤ sb)
    (hsa : sa + d ≤ st) (hsb : sb + d ≤ st) :
    max a b + d ≤ st := by omega

theorem actual_model_counts :
    76610 < (80514 : Nat) ∧ 80514 - 76610 = (3904 : Nat) ∧
    2*78016 = (156032 : Nat) := by decide

#print axioms read_written
#print axioms read_other
#print axioms put_commute
#print axioms xor_commute
#print axioms independent_hmr
#print axioms renamed_guard
#print axioms hmr_coin_swap
#print axioms swap_involutive
#print axioms reuse_preserves_live
#print axioms allocate_new
#print axioms read_live
#print axioms critical_lower
#print axioms actual_model_counts
end SSATemporal
