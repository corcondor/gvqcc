import Std

/-!
A semantic certificate for the classical-ID compaction in the integrated
316k circuit (raw SHA-256 53af3b2fc9285a3ffab0deab4f42ad822725f30c175422e0412d69fc8f355b6a).
The finite binary mapping and all opcode columns were checked independently.
This is a conditional semantic theorem, not a proof of the physical decoder
or of the 154 donor patches' local contracts.
-/
namespace GrayIntegrated

def put (a : Nat → Bool) (i : Nat) (v : Bool) : Nat → Bool :=
  fun j => if j = i then v else a j

theorem put_pull (f : Nat → Nat)
    (hinj : ∀ i j, f i = f j → i = j)
    (a : Nat → Bool) (i : Nat) (v : Bool) :
    (fun j => put a (f i) v (f j)) = put (fun j => a (f j)) i v := by
  funext j
  by_cases h : j = i
  · subst j
    simp [put]
  · have h' : f j ≠ f i := fun he => h (hinj j i he)
    simp [put, h, h']

-- Complete a partial, collision-free map into a total injection by placing
-- unused logical IDs outside the compact physical range.
def extend (m : Nat → Option Nat) (n i : Nat) : Nat :=
  match m i with
  | some k => k
  | none => n + i

theorem extend_injective (m : Nat → Option Nat) (n : Nat)
    (hinj : ∀ i j k, m i = some k → m j = some k → i = j)
    (hbound : ∀ i k, m i = some k → k < n) :
    ∀ i j, extend m n i = extend m n j → i = j := by
  intro i j h
  cases hi : m i with
  | none =>
    cases hj : m j with
    | none =>
      simp only [extend, hi, hj] at h
      omega
    | some y =>
      have hy := hbound j y hj
      simp only [extend, hi, hj] at h
      omega
  | some x =>
    cases hj : m j with
    | none =>
      have hx := hbound i x hi
      simp only [extend, hi, hj] at h
      omega
    | some y =>
      have hxy : x = y := by simpa only [extend, hi, hj] using h
      subst y
      exact hinj i j x hi hj

theorem extend_used (m : Nat → Option Nat) (n i k : Nat)
    (h : m i = some k) : extend m n i = k := by
  simp [extend, h]

structure State where
  q : Nat → Bool
  c : Nat → Bool
  phase : Bool
  paid : Nat
  stack : List Bool

def pull (f : Nat → Nat) (s : State) : State :=
  { q := s.q, c := fun i => s.c (f i), phase := s.phase,
    paid := s.paid, stack := s.stack }

abbrev Guard := Option (Nat × Bool)

def renameGuard (f : Nat → Nat) : Guard → Guard
  | none => none
  | some (i, pol) => some (f i, pol)

def enabled (s : State) (g : Guard) : Bool :=
  s.stack.headD true && (match g with
  | none => true
  | some (i, pol) => s.c i == pol)

theorem enabled_rename (f : Nat → Nat) (s : State) (g : Guard) :
    enabled s (renameGuard f g) = enabled (pull f s) g := by
  cases g with
  | none => rfl
  | some p => cases p; rfl

-- Operations used by the archived DQI evaluator. HMR takes its next coin as
-- an explicit argument; pairing the same coins preserves RNG consumption.
inductive Op where
  | x (t : Nat)
  | reset (t : Nat)
  | cx (a t : Nat)
  | ccx (a b t : Nat)
  | swap (a b : Nat)
  | cswap (c a b : Nat)
  | phase0
  | z (a : Nat)
  | cz (a b : Nat)
  | ccz (a b c : Nat)
  | hmr (a dst : Nat) (coin : Bool)
  | bset (dst : Nat) (v : Bool)
  | bflip (dst : Nat)

def renameOp (f : Nat → Nat) : Op → Op
  | .hmr a dst coin => .hmr a (f dst) coin
  | .bset dst v => .bset (f dst) v
  | .bflip dst => .bflip (f dst)
  | o => o

def executeOp (active : Bool) (o : Op) (s : State) : State :=
  if active then
    match o with
    | .x t => {s with q := put s.q t (!s.q t)}
    | .reset t => {s with q := put s.q t false}
    | .cx a t => {s with q := put s.q t (s.q t ^^ s.q a)}
    | .ccx a b t =>
        {s with q := put s.q t (s.q t ^^ (s.q a && s.q b)), paid := s.paid + 1}
    | .swap a b =>
        {s with q := put (put s.q a (s.q b)) b (s.q a)}
    | .cswap c a b =>
        let d := s.q c && (s.q a ^^ s.q b)
        {s with q := put (put s.q a (s.q a ^^ d)) b (s.q b ^^ d), paid := s.paid + 1}
    | .phase0 => {s with phase := !s.phase}
    | .z a => {s with phase := s.phase ^^ s.q a}
    | .cz a b => {s with phase := s.phase ^^ (s.q a && s.q b)}
    | .ccz a b c =>
        {s with phase := s.phase ^^ (s.q a && s.q b && s.q c), paid := s.paid + 1}
    | .hmr a dst coin =>
        {s with q := put s.q a false, c := put s.c dst coin,
                phase := s.phase ^^ (coin && s.q a)}
    | .bset dst v => {s with c := put s.c dst v}
    | .bflip dst => {s with c := put s.c dst (!s.c dst)}
  else s

theorem execute_rename (f : Nat → Nat)
    (hinj : ∀ i j, f i = f j → i = j)
    (active : Bool) (o : Op) (s : State) :
    pull f (executeOp active (renameOp f o) s) =
      executeOp active o (pull f s) := by
  cases active <;> cases o <;>
    simp [executeOp, renameOp, pull, put_pull f hinj]

inductive Gate where
  | exec (g : Guard) (o : Op)
  | push (g : Guard)
  | pop

def renameGate (f : Nat → Nat) : Gate → Gate
  | .exec g o => .exec (renameGuard f g) (renameOp f o)
  | .push g => .push (renameGuard f g)
  | .pop => .pop

def step (g : Gate) (s : State) : State :=
  match g with
  | .exec c o => executeOp (enabled s c) o s
  | .push c => {s with stack := enabled s c :: s.stack}
  | .pop => {s with stack := s.stack.tail}

theorem step_rename (f : Nat → Nat)
    (hinj : ∀ i j, f i = f j → i = j)
    (g : Gate) (s : State) :
    pull f (step (renameGate f g) s) = step g (pull f s) := by
  cases g with
  | exec c o =>
    change pull f (executeOp (enabled s (renameGuard f c)) (renameOp f o) s) =
      executeOp (enabled (pull f s) c) o (pull f s)
    rw [enabled_rename]
    exact execute_rename f hinj _ _ _
  | push c =>
    change pull f {s with stack := enabled s (renameGuard f c) :: s.stack} =
      {(pull f s) with stack := enabled (pull f s) c :: (pull f s).stack}
    rw [enabled_rename]
    rfl
  | pop => rfl

def run : List Gate → State → State
  | [], s => s
  | g :: gs, s => run gs (step g s)

theorem run_rename (f : Nat → Nat)
    (hinj : ∀ i j, f i = f j → i = j)
    (gs : List Gate) (s : State) :
    pull f (run (gs.map (renameGate f)) s) = run gs (pull f s) := by
  induction gs generalizing s with
  | nil => rfl
  | cons g gs ih =>
    simp only [List.map_cons, run]
    rw [ih, step_rename f hinj]

-- Includes phase, all quantum bits, executed paid, and stack equality.
theorem run_observables (f : Nat → Nat)
    (hinj : ∀ i j, f i = f j → i = j)
    (gs : List Gate) (s : State) :
    let a := run (gs.map (renameGate f)) s
    let b := run gs (pull f s)
    a.q = b.q ∧ a.phase = b.phase ∧ a.paid = b.paid ∧ a.stack = b.stack := by
  have h := run_rename f hinj gs s
  change (run (gs.map (renameGate f)) s).q = (run gs (pull f s)).q ∧
    (run (gs.map (renameGate f)) s).phase = (run gs (pull f s)).phase ∧
    (run (gs.map (renameGate f)) s).paid = (run gs (pull f s)).paid ∧
    (run (gs.map (renameGate f)) s).stack = (run gs (pull f s)).stack
  have hq := congrArg State.q h
  have hp := congrArg State.phase h
  have hc := congrArg State.paid h
  have hs := congrArg State.stack h
  exact ⟨hq, hp, hc, hs⟩

theorem public_read (f : Nat → Nat) (s : State) (i : Nat)
    (h : f i = i) : (pull f s).c i = s.c i := by
  change s.c (f i) = s.c i
  rw [h]

theorem run_append (a b : List Gate) (s : State) :
    run (a ++ b) s = run b (run a s) := by
  induction a generalizing s with
  | nil => rfl
  | cons g gs ih =>
    simp only [List.cons_append, run]
    exact ih (step g s)

-- Physical splicing is sound if the local equivalence is proved on its
-- reachable boundary state. This does not assume that a seam match alone
-- proves local equivalence.
theorem splice_reachable (pre old new suffix : List Gate) (s : State)
    (h : run old (run pre s) = run new (run pre s)) :
    run ((pre ++ old) ++ suffix) s =
      run ((pre ++ new) ++ suffix) s := by
  simp only [run_append]
  rw [h]

-- Classical comparator bit from the fused selector.
def cmpStep (gt a b : Bool) : Bool :=
  (if a ^^ b then false else gt ^^ a) ^^ a

theorem compare_bit (gt a b : Bool) :
    cmpStep gt a b = (if a = b then gt else a) := by
  cases gt <;> cases a <;> cases b <;> decide

theorem xor_exchange (a b sw : Bool) :
    (let d := a ^^ b
     let u := if sw then a ^^ d else a
     (u, d ^^ u)) = (if sw then (b,a) else (a,b)) := by
  cases a <;> cases b <;> cases sw <;> decide

theorem conditional_increment_no_wrap (n cap : Nat) (h : n ≤ cap) :
    (if n = cap then n else n + 1) ≤ cap := by
  split <;> omega

theorem gate_totals :
    (311032 : Nat) + 6818 + 108 = 317958 ∧
    (311200 : Nat) + 6650 + 108 = 317958 ∧
    (311200 : Nat) - 311032 = 168 := by decide

theorem instruction_budget :
    (498721668 : Nat) - 345150 + 389411 = 498765929 ∧
    (498765929 : Nat) + 234071 = 499000000 ∧
    (498765929 : Nat) < 499000000 := by decide

theorem classical_budget :
    (475147 : Nat) + 526281 = 1001428 ∧
    (475146 : Nat) < 699050 ∧
    (49140 : Nat) ≤ 475147 := by decide

theorem detector_clean_gap :
    (816 : Nat) + 84 = 900 ∧ (60 : Nat) + 24 = 84 ∧ (60 : Nat) < 84 := by decide

theorem detector_paid :
    2 * (96 + 96 + 36 + 36) + 85 = (613 : Nat) ∧
    2 * 584 + 14 + 15 = (1197 : Nat) ∧
    2 * 589 + 13 + 14 - 1197 = (8 : Nat) := by decide

-- The sum over the four independent, equally likely coin branches is four
-- times the expected paid. No independence or uniformity claim about the
-- actual physical sampler is made by this finite arithmetic lemma.
def paid613 (a b : Bool) : Nat :=
  584 + (if a then 14 else 0) + (if b then 15 else 0)

theorem detector_four_branches :
    paid613 false false + paid613 false true +
    paid613 true false + paid613 true true = 2394 := by decide

end GrayIntegrated

#print axioms GrayIntegrated.put_pull
#print axioms GrayIntegrated.extend_injective
#print axioms GrayIntegrated.extend_used
#print axioms GrayIntegrated.enabled_rename
#print axioms GrayIntegrated.execute_rename
#print axioms GrayIntegrated.step_rename
#print axioms GrayIntegrated.run_rename
#print axioms GrayIntegrated.run_observables
#print axioms GrayIntegrated.public_read
#print axioms GrayIntegrated.run_append
#print axioms GrayIntegrated.splice_reachable
#print axioms GrayIntegrated.compare_bit
#print axioms GrayIntegrated.xor_exchange
#print axioms GrayIntegrated.conditional_increment_no_wrap
#print axioms GrayIntegrated.gate_totals
#print axioms GrayIntegrated.instruction_budget
#print axioms GrayIntegrated.classical_budget
#print axioms GrayIntegrated.detector_clean_gap
#print axioms GrayIntegrated.detector_paid
#print axioms GrayIntegrated.detector_four_branches
