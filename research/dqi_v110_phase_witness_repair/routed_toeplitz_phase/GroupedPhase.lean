import Std
namespace GroupedPhase

theorem frame_step (pivot prev next : Bool) :
    ((pivot ^^ prev) ^^ (prev ^^ next)) = (pivot ^^ next) := by
  cases pivot <;> cases prev <;> cases next <;> decide

theorem frame_restore (pivot prev : Bool) :
    ((pivot ^^ prev) ^^ prev) = pivot := by
  cases pivot <;> cases prev <;> decide

theorem mask_distributive (m x y : Bool) :
    (m && (x ^^ y)) = ((m && x) ^^ (m && y)) := by
  cases m <;> cases x <;> cases y <;> decide

theorem phase_mask_merge (m n a b : Bool) :
    (((m ^^ n) && a) && b) = (((m && a) && b) ^^ ((n && a) && b)) := by
  cases m <;> cases n <;> cases a <;> cases b <;> decide

theorem grouped_term (m a b : Bool) :
    (m && (a && b)) = ((m && a) && b) := by
  cases m <;> cases a <;> cases b <;> decide

theorem uncompute_keeps_target (t a b : Bool) :
    ((t ^^ (a && b)) ^^ (a && b)) = t := by
  cases t <;> cases a <;> cases b <;> decide

theorem transport_hmr_phase (coin t a b : Bool) :
    (coin && (t ^^ (a && b))) = ((coin && t) ^^ ((coin && a) && b)) := by
  cases coin <;> cases t <;> cases a <;> cases b <;> decide

theorem transport_alias_mask (m t a b : Bool) :
    ((m && (t ^^ (a && b))) && a) =
      (((m && t) && a) ^^ ((m && a) && b)) := by
  cases m <;> cases t <;> cases a <;> cases b <;> decide

#print axioms frame_step
#print axioms frame_restore
#print axioms mask_distributive
#print axioms phase_mask_merge
#print axioms grouped_term
#print axioms uncompute_keeps_target
#print axioms transport_hmr_phase
#print axioms transport_alias_mask
end GroupedPhase
