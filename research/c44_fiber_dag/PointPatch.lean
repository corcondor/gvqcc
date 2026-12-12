import Std

namespace C44.PointPatch

/-- Control synthesized by intersecting a 7-bit high address indicator
    with a 4-bit low address indicator. -/
def matchPoint (h h0 : Fin 128) (l l0 : Fin 16) : Bool :=
  decide (h = h0) && decide (l = l0)

theorem point_iff (h h0 : Fin 128) (l l0 : Fin 16) :
    matchPoint h h0 l l0 = true ↔ h = h0 ∧ l = l0 := by simp [matchPoint]

/-- For each non-pivot output, compute the final value of the actual
    CNOT–Toffoli–CNOT dirty fanout sequence. The initial pivot can be dirty. -/
theorem dirty_fanout (old pivot a b selected : Bool) :
    Bool.xor (Bool.xor old (selected && pivot))
      (selected && Bool.xor pivot (a && b)) =
      Bool.xor old (selected && (a && b)) := by
  cases old <;> cases pivot <;> cases a <;> cases b <;> cases selected <;> decide

/-- For a selected output, patching an old word with old XOR wanted
    produces wanted. -/
theorem point_patch (old wanted selected : Bool) :
    Bool.xor old (selected && Bool.xor old wanted) =
      (if selected then wanted else old) := by
  cases old <;> cases wanted <;> cases selected <;> decide

/-- A bank loads the XOR between its consecutive endpoints; the patch must
    use the XOR of both endpoint changes for the same bank. -/
theorem transition_mask (left right leftDelta rightDelta : Bool) :
    Bool.xor (Bool.xor left right) (Bool.xor leftDelta rightDelta) =
    Bool.xor (Bool.xor left leftDelta) (Bool.xor right rightDelta) := by
  cases left <;> cases right <;> cases leftDelta <;> cases rightDelta <;> decide

end C44.PointPatch

#print axioms C44.PointPatch.point_iff
#print axioms C44.PointPatch.dirty_fanout
#print axioms C44.PointPatch.point_patch
#print axioms C44.PointPatch.transition_mask

namespace C44.PointPatch

/-- The installed patch on the 3157 parent uses these four care rows. -/
def points : List (Nat × Nat × Nat × Nat × Nat) :=
  [(182,0,11,6,1547), (429,2,26,13,1219), (697,4,43,9,1544), (905,6,56,9,1223)]

theorem concrete_groups :
    points.all (fun ⟨a,g,h,l,d⟩ =>
      76 ≤ a && a < 1219 && h < 77 && l < 16 && a == 16*h+l &&
      (a-76)/127 == g && 1219 ≤ d && d < 2048) = true := by decide

theorem concrete_disjoint : (points.map (·.1)).Nodup := by decide

/-- Every legal input activates at most one physical point product. -/
theorem concrete_no_overlap :
    (List.range 1219).all (fun x =>
      (points.filter (fun ⟨_,_,h,l,_⟩ => x / 16 == h && x % 16 == l)).length ≤ 1) = true := by
  set_option maxRecDepth 8096 in
    decide +kernel

end C44.PointPatch

#print axioms C44.PointPatch.concrete_groups
#print axioms C44.PointPatch.concrete_disjoint
#print axioms C44.PointPatch.concrete_no_overlap
