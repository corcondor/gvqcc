import Std

namespace C44.FiberDAG

/-- Activate a partner exchange only on the selected dyads. -/
def exchange {A : Type} (partner : A → A) (select : A → Bool) (x : A) : A :=
  if select x then partner x else x

theorem exchange_involutive {A : Type} (partner : A → A) (select : A → Bool)
    (reverse : ∀ x, partner (partner x) = x)
    (stable : ∀ x, select (partner x) = select x) (x : A) :
    exchange partner select (exchange partner select x) = x := by
  cases h : select x <;> simp [exchange, h, stable, reverse]

/-- Only active pairs have to belong to the same group. -/
theorem exchange_group {A G : Type} (partner : A → A) (select : A → Bool)
    (group : A → G)
    (compatible : ∀ x, select x = true → group (partner x) = group x) (x : A) :
    group (exchange partner select x) = group x := by
  cases h : select x with
  | false => simp [exchange, h]
  | true => simpa [exchange, h] using compatible x h

theorem exchange_outside {A : Type} (partner : A → A) (select : A → Bool) (x : A)
    (inactive : select x = false) : exchange partner select x = x := by
  simp [exchange, inactive]

/-- The untouched coordinates may include the group, period and bank. The
    selector is independent of the updated bit, but may be nonlinear in all
    of the remaining coordinates. -/
def shear {U : Type} (select : U → Bool) (x : U × Bool) : U × Bool :=
  (x.1, Bool.xor x.2 (select x.1))

theorem shear_involutive {U : Type} (select : U → Bool) (x : U × Bool) :
    shear select (shear select x) = x := by
  rcases x with ⟨u, b⟩
  cases b <;> cases h : select u <;> simp [shear, h, Bool.xor]

theorem shear_keeps_fiber {U G : Type} (select : U → Bool) (fiber : U → G)
    (x : U × Bool) : fiber (shear select x).1 = fiber x.1 := rfl

/-- Pull a word table through the inverse coordinates. The row decoder
    evaluates exactly the original word, for any word type. -/
theorem table_after_exchange {A W : Type} (forward inverse : A → A)
    (cancel : ∀ x, inverse (forward x) = x) (word : A → W) (x : A) :
    (fun y => word (inverse y)) (forward x) = word x := congrArg word (cancel x)

inductive Node where
  | bit (v : Bool)
  | wire (i : Nat)
  | xor (i j : Nat)
  | and (i j : Nat)

def Node.eval : Node → List Bool → Bool
  | .bit v, _ => v
  | .wire i, st => st.getD i false
  | .xor i j, st => Bool.xor (st.getD i false) (st.getD j false)
  | .and i j, st => st.getD i false && st.getD j false

/-- SSA execution. Each new node can feed any later node or output. -/
def run : List Node → List Bool → List Bool
  | [], st => st
  | n :: tail, st => run tail (Node.eval n st :: st)

/-- If synthesis matches all input features after the coordinate change,
    the entire cache and every readout index match. -/
theorem shared_outputs {A : Type} (perm : A → A) (old new : A → List Bool)
    (features : ∀ x, new (perm x) = old x) (nodes : List Node)
    (outputs : List Nat) (x : A) :
    outputs.map (fun i => (run nodes (new (perm x))).getD i false) =
      outputs.map (fun i => (run nodes (old x)).getD i false) := by
  rw [features]

/-- The resident product is computed once, then its consumers use CNOT
    fanout according to a constant output mask. -/
def fanout {I : Type} (acc mask : I → Bool) (product : Bool) : I → Bool :=
  fun i => Bool.xor (acc i) (mask i && product)

theorem distribute_cached {I : Type} (acc mask : I → Bool) (a b : Bool) (i : I) :
    fanout acc mask (a && b) i = Bool.xor (acc i) (mask i && (a && b)) := rfl

/-- X-basis erasure of a clean computed product contributes m*a*b in
    the sign exponent. A classically controlled CZ uses the same exponent. -/
theorem erase_product_phase (phase m a b : Bool) :
    Bool.xor (Bool.xor phase (m && (a && b))) (m && (a && b)) = phase := by
  cases phase <;> cases m <;> cases a <;> cases b <;> decide

/-- Across the two members of a dyad, the pullback changes a word bit
    exactly when selection and the Boolean directional derivative are both true. -/
theorem pullback_delta (v w active : Bool) :
    Bool.xor v (if active then w else v) = (active && Bool.xor v w) := by
  cases v <;> cases w <;> cases active <;> decide

end C44.FiberDAG

#print axioms C44.FiberDAG.exchange_involutive
#print axioms C44.FiberDAG.exchange_group
#print axioms C44.FiberDAG.exchange_outside
#print axioms C44.FiberDAG.shear_involutive
#print axioms C44.FiberDAG.shear_keeps_fiber
#print axioms C44.FiberDAG.table_after_exchange
#print axioms C44.FiberDAG.shared_outputs
#print axioms C44.FiberDAG.distribute_cached
#print axioms C44.FiberDAG.erase_product_phase
#print axioms C44.FiberDAG.pullback_delta
