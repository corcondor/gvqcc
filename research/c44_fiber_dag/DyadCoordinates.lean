import Std

namespace C44.DyadCoordinates

def exchange {A : Type} [DecidableEq A] (a b x : A) : A :=
  if x = a then b else if x = b then a else x

theorem involution {A : Type} [DecidableEq A] {a b : A} (ab : a ≠ b) (x : A) :
    exchange a b (exchange a b x) = x := by
  by_cases ha : x = a
  · subst x; simp [exchange, Ne.symm ab]
  by_cases hb : x = b
  · subst x; simp [exchange, Ne.symm ab]
  simp [exchange, ha, hb]

theorem groups {A G : Type} [DecidableEq A] (g : A → G) {a b : A}
    (same : g a = g b) (x : A) : g (exchange a b x) = g x := by
  by_cases ha : x = a
  · subst x; simp [exchange, same]
  by_cases hb : x = b
  · subst x; simp [exchange, ha, same]
  simp [exchange, ha, hb]

/-- The actual high AND (lowA XOR lowB) selector for a dyad. Its support
    is exactly the two specified addresses when their low parts are distinct. -/
theorem shared_selector (h h0 : Fin 128) (l a b : Fin 16) (ab : a ≠ b) :
    (decide (h = h0) && Bool.xor (decide (l = a)) (decide (l = b))) = true ↔
      h = h0 ∧ (l = a ∨ l = b) := by
  by_cases ha : l = a
  · subst l; simp [ab, Bool.xor]
  by_cases hb : l = b
  · subst l; simp [ha, Bool.xor]
  simp [ha, hb, Bool.xor]

/-- A pair-local table exchange changes each of the two endpoint bits by
    the same XOR mask. All output bits of the selected block can share it. -/
theorem word_delta {A : Type} [DecidableEq A] (word : A → Bool) {a b : A}
    (x : A) :
    Bool.xor (word x) (word (exchange a b x)) =
      ((decide (x = a) || decide (x = b)) && Bool.xor (word a) (word b)) := by
  by_cases ha : x = a
  · subst x; simp [exchange]
  by_cases hb : x = b
  · subst x; simp [exchange, ha, Bool.xor_comm]
  simp [exchange, ha, hb]

def installed : List (Nat × Nat × Nat × Nat) := [
  (371,380,6,2),
  (693,701,5,4),
  (579,583,13,3),
  (404,405,11,2),
  (569,573,4,3),
  (358,362,8,2),
  (343,348,4,2),
  (153,156,5,0),
  (448,453,7,2),
  (832,833,10,5),
  (166,168,2,0),
  (306,316,0,1),
  (626,639,9,4),
  (704,709,3,4),
  (694,699,9,4),
  (370,382,3,2),
  (375,378,13,2),
  (584,591,5,4),
  (422,423,2,2),
  (283,286,8,1),
  (614,623,10,4),
  (576,582,10,3),
  (578,581,10,3),
  (630,637,14,4),
  (130,134,3,0),
  (1014,1017,11,7),
  (203,205,1,1),
  (887,893,2,6),
  (294,301,12,1),
  (478,479,12,3),
  (170,174,11,0),
  (411,415,9,2),
  (324,328,3,1),
  (1058,1069,10,7),
  (192,196,14,0)]

theorem instance_support :
    installed.length = 35 ∧
    (installed.flatMap (fun ⟨a,b,_,_⟩ => [a,b])).Nodup ∧
    installed.all (fun ⟨a,b,k,g⟩ => 76 ≤ a && a < b && b < 1219 && k < 15 &&
        a / 16 == b / 16 && a % 16 != b % 16 &&
        (a-76)/127 == g && (b-76)/127 == g) = true := by
  decide +kernel

/-- Each modified block contributes to the incoming and outgoing difference
    tables, with only one contribution for the last block. -/
theorem instance_endpoint_budget :
    (installed.map (fun ⟨_,_,k,_⟩ => if k = 14 then 1 else 2)).sum = 68 := by
  decide +kernel

/-- Changing absolute block k changes the incoming difference at k and, when
    it exists, the outgoing difference at k+1. This vector agrees with the
    first-to-last paid differences extracted from the 15 rebuilt files. -/
theorem instance_bank_budget :
    (List.range 15).map (fun j => (installed.filter (fun ⟨_,_,k,_⟩ =>
        k == j || k+1 == j)).length) =
      [1,2,4,7,6,5,4,2,3,5,8,8,5,4,4] := by decide +kernel

end C44.DyadCoordinates

#print axioms C44.DyadCoordinates.involution
#print axioms C44.DyadCoordinates.groups
#print axioms C44.DyadCoordinates.shared_selector
#print axioms C44.DyadCoordinates.word_delta
#print axioms C44.DyadCoordinates.instance_support
#print axioms C44.DyadCoordinates.instance_endpoint_budget
#print axioms C44.DyadCoordinates.instance_bank_budget
