import Std

namespace GrayTransportV5

/-- Classical IDs are the only relabelled objects. The payload can contain all
quantum values, phase, gate counters and other classical-independent state. -/
structure Store (ι σ : Type) where
  bits : ι → Bool
  payload : σ
  scopes : List Bool

def pull (f : α → β) (s : Store β σ) : Store α σ :=
  ⟨fun i => s.bits (f i), s.payload, s.scopes⟩

def put [DecidableEq α] (s : Store α σ) (i : α) (v : Bool) : Store α σ :=
  {s with bits := fun j => if j = i then v else s.bits j}

theorem pull_put [DecidableEq α] [DecidableEq β] (f : α → β)
    (inj : ∀ i j, f i = f j → i = j) (s : Store β σ) (i : α) (v : Bool) :
    pull f (put s (f i) v) = put (pull f s) i v := by
  cases s with
  | mk bits payload scopes =>
    have hbits : (fun j => if f j = f i then v else bits (f j)) =
        (fun j => if j = i then v else bits (f j)) := by
      funext j
      by_cases h : j = i
      · subst j
        simp
      · have hf : f j ≠ f i := fun e => h (inj j i e)
        simp [h, hf]
    simp only [pull, put]
    rw [hbits]

/-- A single guard may be positive or negative (the KMB high condition bit). -/
abbrev Guard (α : Type) := Option (α × Bool)

def mapGuard (f : α → β) : Guard α → Guard β
  | none => none
  | some (i, neg) => some (f i, neg)

def enabled (s : Store α σ) : Guard α → Bool
  | none => s.scopes.headD true
  | some (i, neg) => s.scopes.headD true && (s.bits i ^^ neg)

theorem enabled_pull (f : α → β) (s : Store β σ) (g : Guard α) :
    enabled (pull f s) g = enabled s (mapGuard f g) := by
  cases g with
  | none => rfl
  | some p => cases p; rfl

inductive Action (α σ : Type) where
  | transform : (σ → σ) → Action α σ
  | set : α → Bool → Action α σ
  | toggle : α → Action α σ
  | hmr : α → Bool → (σ → σ) → Action α σ

def mapAction (f : α → β) : Action α σ → Action β σ
  | .transform k => .transform k
  | .set i v => .set (f i) v
  | .toggle i => .toggle (f i)
  | .hmr i coin k => .hmr (f i) coin k

def act [DecidableEq α] (a : Action α σ) (s : Store α σ) : Store α σ :=
  match a with
  | .transform k => {s with payload := k s.payload}
  | .set i v => put s i v
  | .toggle i => put s i (!s.bits i)
  | .hmr i coin k => put {s with payload := k s.payload} i coin

theorem pull_act [DecidableEq α] [DecidableEq β] (f : α → β)
    (inj : ∀ i j, f i = f j → i = j) (a : Action α σ) (s : Store β σ) :
    pull f (act (mapAction f a) s) = act a (pull f s) := by
  cases a with
  | transform k => rfl
  | set i v => exact pull_put f inj s i v
  | toggle i => exact pull_put f inj s i (!s.bits (f i))
  | hmr i coin k =>
    exact pull_put f inj {s with payload := k s.payload} i coin

inductive Op (α σ : Type) where
  | gate : Guard α → Action α σ → Op α σ
  | push : Guard α → Op α σ
  | pop : Op α σ

def mapOp (f : α → β) : Op α σ → Op β σ
  | .gate g a => .gate (mapGuard f g) (mapAction f a)
  | .push g => .push (mapGuard f g)
  | .pop => .pop

def step [DecidableEq α] (o : Op α σ) (s : Store α σ) : Store α σ :=
  match o with
  | .gate g a => if enabled s g then act a s else s
  | .push g => {s with scopes := enabled s g :: s.scopes}
  | .pop => {s with scopes := s.scopes.tail}

theorem pull_step [DecidableEq α] [DecidableEq β] (f : α → β)
    (inj : ∀ i j, f i = f j → i = j) (o : Op α σ) (s : Store β σ) :
    pull f (step (mapOp f o) s) = step o (pull f s) := by
  cases o with
  | gate g a =>
    change pull f (if enabled s (mapGuard f g) then act (mapAction f a) s else s) =
      (if enabled (pull f s) g then act a (pull f s) else pull f s)
    rw [← enabled_pull f s g]
    by_cases h : enabled (pull f s) g = true
    · simp [h, pull_act f inj]
    · simp [h]
  | push g =>
    cases g with
    | none => rfl
    | some p => cases p; rfl
  | pop => rfl

def run [DecidableEq α] : List (Op α σ) → Store α σ → Store α σ
  | [], s => s
  | o :: os, s => run os (step o s)

theorem pull_run [DecidableEq α] [DecidableEq β] (f : α → β)
    (inj : ∀ i j, f i = f j → i = j) (os : List (Op α σ)) (s : Store β σ) :
    pull f (run (os.map (mapOp f)) s) = run os (pull f s) := by
  induction os generalizing s with
  | nil => rfl
  | cons o os ih =>
    simp only [List.map_cons, run]
    rw [ih, pull_step f inj]

theorem payload_preserved [DecidableEq α] [DecidableEq β] (f : α → β)
    (inj : ∀ i j, f i = f j → i = j) (os : List (Op α σ)) (s : Store β σ) :
    (run (os.map (mapOp f)) s).payload = (run os (pull f s)).payload :=
  congrArg Store.payload (pull_run f inj os s)

theorem public_preserved [DecidableEq α] [DecidableEq β] (f : α → β)
    (inj : ∀ i j, f i = f j → i = j) (os : List (Op α σ)) (s : Store β σ) (i : α) :
    (run (os.map (mapOp f)) s).bits (f i) = (run os (pull f s)).bits i :=
  congrArg (fun t : Store α σ => t.bits i) (pull_run f inj os s)

theorem run_append [DecidableEq α] (xs ys : List (Op α σ)) (s : Store α σ) :
    run (xs ++ ys) s = run ys (run xs s) := by
  induction xs generalizing s with
  | nil => rfl
  | cons x xs ih => simp only [List.cons_append, run, ih]

/-- Physical splice is valid if the actual prefix state has an equal
boundary state after either fragment. This condition must be established
for each replacement; identical old instructions alone do not establish it. -/
theorem splice_at [DecidableEq α] (pre old new tail : List (Op α σ))
    (s : Store α σ) (h : run old (run pre s) = run new (run pre s)) :
    run (pre ++ old ++ tail) s = run (pre ++ new ++ tail) s := by
  simp only [run_append]
  rw [h]

/-- Bit-serial comparison in gray_joint_fused.cpp: store b XOR a in b
until the subsequent exchange/restoration. -/
def clearIf (x g : Bool) : Bool := if g then false else x

def cmpBit (a b gt : Bool) : Bool :=
  clearIf (gt ^^ a) (a ^^ b) ^^ a

theorem compare_bit (a b gt : Bool) :
    cmpBit a b gt = (if a ^^ b then a else gt) := by
  cases a <;> cases b <;> cases gt <;> decide

def fusedSwap (a b g : Bool) : Bool × Bool :=
  let d := a ^^ b
  let a' := if g then a ^^ d else a
  (a', d ^^ a')

theorem fused_swap (a b g : Bool) :
    fusedSwap a b g = (if g then (b,a) else (a,b)) := by
  cases a <;> cases b <;> cases g <;> decide

/-- Original flip/clear/flip and high-bit negated condition are identical;
the counter data bit is unchanged. -/
theorem saturation_negative_guard (sat b : Bool) :
    (clearIf sat (!b), !(!b)) = (clearIf sat (!b), b) := by
  cases sat <;> cases b <;> decide

/-- HMR cleanup of a clean computed product, with explicit measurement coin. -/
theorem hmr_product_debt (a b m p : Bool) :
    ((p ^^ (m && (a && b))) ^^ (m && a && b)) = p := by
  cases a <;> cases b <;> cases m <;> cases p <;> decide

/-- Checked numerical consequences of the frozen v5 audit receipts,
not a proof of the C++ reader or the binary payload. -/
theorem v5_resource_bounds :
    475147 < 699050 ∧ 498765929 < 499000000 ∧
    311032 + 6818 + 108 = 317958 ∧
    311200 + 6650 + 108 = 317958 ∧
    1001428 - 475147 = 526281 ∧
    499000000 - 498765929 = 234071 := by decide

#print axioms pull_put
#print axioms enabled_pull
#print axioms pull_act
#print axioms pull_step
#print axioms pull_run
#print axioms payload_preserved
#print axioms public_preserved
#print axioms run_append
#print axioms splice_at
#print axioms compare_bit
#print axioms fused_swap
#print axioms saturation_negative_guard
#print axioms hmr_product_debt
#print axioms v5_resource_bounds
end GrayTransportV5
