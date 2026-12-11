/- The intervening arithmetic and its replacement induce the same map. -/

theorem composeEquivalentBlock {State : Type} (before after original replacement : State → State)
    (equivalent : ∀ x, replacement x = original x) (input : State) :
    after (replacement (before input)) = after (original (before input)) := by
  rw [equivalent]

theorem preserveCnotCancellation {State : Type} (first last original replacement : State → State)
    (equivalent : ∀ x, replacement x = original x)
    (oldCancellation : ∀ x, last (original (first x)) = original x) (input : State) :
    last (replacement (first input)) = replacement input := by
  simp only [equivalent]
  exact oldCancellation input

theorem preserveCnotAggregation {State : Type}
    (first last combined original replacement : State → State)
    (equivalent : ∀ x, replacement x = original x)
    (oldAggregation : ∀ x, last (original (first x)) = combined (original x)) (input : State) :
    last (replacement (first input)) = combined (replacement input) := by
  simp only [equivalent]
  exact oldAggregation input

#print axioms composeEquivalentBlock
#print axioms preserveCnotCancellation
#print axioms preserveCnotAggregation
