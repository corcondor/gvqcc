/-! Local fail-closed selection and arithmetic. Not whole-circuit equivalence. -/
namespace MeasurementAdmission
def select (g old new : Bool) : Bool := if g then new else old
theorem selector_sound (g old new want : Bool)
    (hold : g = false → old = want) (hnew : g = true → new = want) :
    select g old new = want := by
  cases g
  · exact hold rfl
  · exact hnew rfl
theorem bad_new_excludes_guard (g old new want : Bool)
    (hne : new ≠ want) (h : select g old new = want) : g = false := by
  cases g
  · rfl
  · exact False.elim (hne h)
def add (x y : Bool) : Bool := x != y
theorem disjoint_additive_commute (x a b : Bool) :
    add (add x a) b = add (add x b) a := by
  cases x <;> cases a <;> cases b <;> decide
theorem additive_inverse (x a : Bool) : add (add x a) a = x := by
  cases x <;> cases a <;> decide
theorem q36c_depth_bucket : 2^26 < 132046043 ∧ 132046043 ≤ 2^27 := by decide
theorem pr392_depth_bucket : 2^28 < 495793857 ∧ 495793857 ≤ 2^29 := by decide
theorem pr392_empirical_buffer_exceeds_31g : (31*2^30 : Nat) < 64*2^29 := by decide
theorem pr513_paid_accounting : 223841 - 2*64 = 223713 ∧ 223757 - 44 = 223713 := by decide
theorem invsqrt_static_not_expected : (1764-1751 : Nat) = 13 ∧ 1435-1435 = 0 := by decide
#print axioms selector_sound
#print axioms bad_new_excludes_guard
#print axioms disjoint_additive_commute
#print axioms additive_inverse
#print axioms q36c_depth_bucket
#print axioms pr392_depth_bucket
#print axioms pr392_empirical_buffer_exceeds_31g
#print axioms pr513_paid_accounting
#print axioms invsqrt_static_not_expected
end MeasurementAdmission
