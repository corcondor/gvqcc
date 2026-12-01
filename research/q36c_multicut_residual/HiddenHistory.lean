namespace HiddenHistory

def residual (parent child : Bool) : Bool := xor parent child

theorem noCommonCorrection (p0 p1 child : Bool) (differs : p0 ≠ p1) :
    ¬ ∃ correction : Bool,
      correction = residual p0 child ∧ correction = residual p1 child := by
  rintro ⟨correction, h0, h1⟩
  have equalResidual : residual p0 child = residual p1 child := h0.symm.trans h1
  apply differs
  cases p0 <;> cases p1 <;> cases child <;> first | rfl | cases equalResidual

end HiddenHistory

#print axioms HiddenHistory.noCommonCorrection
