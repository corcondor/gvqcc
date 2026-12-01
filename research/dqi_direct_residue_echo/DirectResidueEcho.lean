import Std

namespace DirectResidueEcho
abbrev Word := Nat → Bool
def add (a b : Word) : Word := fun i => a i ^^ b i

theorem add_assoc (a b c : Word) : add (add a b) c = add a (add b c) := by
  funext i
  unfold add
  cases a i <;> cases b i <;> cases c i <;> decide

theorem add_cancel (a b : Word) : add (add a b) b = a := by
  funext i
  unfold add
  cases a i <;> cases b i <;> decide

def evalLinear (mul : Word → Word → Word) (h0 h1 x : Word) :=
  add h0 (mul h1 x)

theorem second_root (mul : Word → Word → Word)
    (distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (h0 h1 x b : Word) :
    add (evalLinear mul h0 h1 x) (mul h1 b) =
      evalLinear mul h0 h1 (add x b) := by
  unfold evalLinear
  rw [distrib, add_assoc]

theorem restore_residue (mul : Word → Word → Word)
    (distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (h0 h1 x b : Word) :
    add (add (evalLinear mul h0 h1 x) (mul h1 b)) (mul h1 (add x b)) = h0 := by
  rw [second_root mul distrib]
  exact add_cancel h0 (mul h1 (add x b))

theorem phase_exact (mul : Word → Word → Word)
    (distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
    (phase : Word → Word → Bool) (h0 h1 x b : Word) :
    (phase x (evalLinear mul h0 h1 x) ^^
      phase (add x b) (add (evalLinear mul h0 h1 x) (mul h1 b))) =
    (phase x (evalLinear mul h0 h1 x) ^^
      phase (add x b) (evalLinear mul h0 h1 (add x b))) := by
  rw [second_root mul distrib]

theorem root_roundtrip (x b : Word) : add (add x b) b = x :=
  add_cancel x b

theorem dirty_echo (d p c : Bool) :
    ((d && c) ^^ ((d ^^ p) && c)) = (p && c) := by
  cases d <;> cases p <;> cases c <;> decide

theorem pair_weights (x y h0 h1 : Bool) :
    ((h0 ^^ (x && h1)) ^^ (h0 ^^ (y && h1))) =
      ((x ^^ y) && h1) := by
  cases x <;> cases y <;> cases h0 <;> cases h1 <;> decide

-- Exact integer totals for the paired fresh 512-lane archived #428 panel.
-- The budget statement is conditional on replacing only the old phase cost.
theorem fresh_budget (overhead : Nat) :
    161845427 - 22619124 + 512 * 34429 + overhead < 512 * 316000 ↔
      overhead < 4938049 := by omega

theorem donor_cost_delta : 35109 - 34429 = 680 := by decide

theorem conditional_instruction_budget (overhead : Nat) :
    498903339 - 4643652 + 3826096 + 154168 + overhead ≤ 499000000 ↔
      overhead ≤ 760049 := by omega

#print axioms add_assoc
#print axioms add_cancel
#print axioms second_root
#print axioms restore_residue
#print axioms phase_exact
#print axioms root_roundtrip
#print axioms dirty_echo
#print axioms pair_weights
#print axioms fresh_budget
#print axioms donor_cost_delta
#print axioms conditional_instruction_budget
end DirectResidueEcho
