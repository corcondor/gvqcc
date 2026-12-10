-- SPDX-License-Identifier: Apache-2.0
namespace ProjectedPhase

-- An X-basis measurement of the saved product produces this phase debt.
theorem repay (a b r p : Bool) :
    Bool.xor (Bool.xor p (r && (a && b))) (r && (a && b)) = p := by
  cases a <;> cases b <;> cases r <;> cases p <;> decide

-- Replacing two factors by their product preserves the phase exponent.
theorem contract (a b rest : Bool) : ((a && b) && rest) = (a && (b && rest)) := by
  cases a <;> cases b <;> cases rest <;> decide

-- Lowering the rank can only add triggers for the phase predicate.
theorem prefix_projection (x y : List Bool) (h : (x ++ y).all id = true) :
    x.all id = true := by
  rw [List.all_append] at h
  cases he : x.all id with
  | false => simp [he] at h
  | true => rfl

-- These and only these values add a new trigger when the tail is omitted.
theorem extra_trigger (head tail : Bool) :
    (head && !(head && tail)) = (head && !tail) := by
  cases head <;> cases tail <;> decide

end ProjectedPhase
