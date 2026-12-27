import Std

namespace C44.TemporalPhase

/-- A residual or a correction coefficient for one measurement outcome. -/
def picked (coin coefficient : Bool) : Bool := coin && coefficient

def parity : List Bool → Bool
  | [] => false
  | b :: bs => Bool.xor b (parity bs)

theorem distributes (coin a b : Bool) :
    picked coin (Bool.xor a b) = Bool.xor (picked coin a) (picked coin b) := by
  cases coin <;> cases a <;> cases b <;> decide

theorem distribute_list (coin : Bool) (terms : List Bool) :
    parity (terms.map (picked coin)) = picked coin (parity terms) := by
  induction terms with
  | nil => cases coin <;> rfl
  | cons a as ih =>
    simp only [List.map_cons, parity, ih, distributes]

/-- Covers an arbitrary number of linear or quadratic future features for one coin. -/
theorem repay (coin debt : Bool) (terms : List Bool) (valid : parity terms = debt) :
    Bool.xor (picked coin debt) (parity (terms.map (picked coin))) = false := by
  rw [distribute_list, valid]
  cases (picked coin debt) <;> rfl

/-- No reachability or probabilistic assumption is needed about the measurement bits.
    The circuit checker separately enforces that gates read an initialized coin. -/
theorem all_coins (events : List (Bool × Bool × List Bool))
    (valid : ∀ e ∈ events, parity e.2.2 = e.2.1) :
    parity (events.map (fun e =>
      Bool.xor (picked e.1 e.2.1) (parity (e.2.2.map (picked e.1))))) = false := by
  induction events with
  | nil => rfl
  | cons e es ih =>
    have he := valid e (List.mem_cons_self)
    have hs : ∀ k ∈ es, parity k.2.2 = k.2.1 := fun k hk =>
      valid k (List.mem_cons_of_mem _ hk)
    simp only [List.map_cons, parity, repay e.1 e.2.1 e.2.2 he, ih hs]
    rfl

end C44.TemporalPhase

#print axioms C44.TemporalPhase.repay
#print axioms C44.TemporalPhase.all_coins
