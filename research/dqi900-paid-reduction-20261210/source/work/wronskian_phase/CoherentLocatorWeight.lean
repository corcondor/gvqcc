/- The Boolean phase identities used at the 900Q Chien scan. -/

theorem factorPublicMask (root amplitude coordinate publicBit : Bool) :
    (root && (Bool.xor amplitude (publicBit && coordinate))) =
      Bool.xor (root && amplitude) (publicBit && (root && coordinate)) := by
  cases root <;> cases amplitude <;> cases coordinate <;> cases publicBit <;> rfl

theorem phaseWeightPreserved (prefixFlag last amplitude : Bool) :
    ((prefixFlag && last) && amplitude) = (prefixFlag && (last && amplitude)) := by
  cases prefixFlag <;> cases last <;> cases amplitude <;> rfl

theorem payPrefixMeasurementDebt (a b c coin₀ coin₁ : Bool) :
    Bool.xor
      (Bool.xor (coin₀ && (a && b)) (coin₁ && ((a && b) && c)))
      (Bool.xor (coin₀ && (a && b)) ((coin₁ && a) && (b && c))) = false := by
  cases a <;> cases b <;> cases c <;> cases coin₀ <;> cases coin₁ <;> rfl

#print axioms factorPublicMask
#print axioms phaseWeightPreserved
#print axioms payPrefixMeasurementDebt
