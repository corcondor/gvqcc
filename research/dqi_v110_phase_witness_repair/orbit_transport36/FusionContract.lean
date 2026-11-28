import Std

namespace GVQCC

/-- XOR shear preserves the residual lane, and is self-inverse in characteristic two. -/
def shear {R : Type} (t : R → Bool) (x : Bool × R) : Bool × R :=
  (x.1 ^^ t x.2, x.2)

theorem shear_involutive {R : Type} (t : R → Bool) (x : Bool × R) :
    shear t (shear t x) = x := by
  rcases x with ⟨b, r⟩
  cases h : t r <;> cases b <;> simp [shear, h]

/-- A frame and its inverse around a phase-only guard never alter the restored data.
This is a contract for an already-verified frame, not a proof for the full KMB. -/
def guardedFrame {S H : Type} (f : S → H) (finv : H → S)
    (isZero : H → Bool) (enable : Bool) (s : S) (phase : Bool) : S × Bool :=
  (finv (f s), phase ^^ (enable && isZero (f s)))

theorem guarded_frame_preserves_value {S H : Type} (f : S → H) (finv : H → S)
    (leftInv : ∀ s, finv (f s) = s) (isZero : H → Bool) (enable : Bool)
    (s : S) (phase : Bool) :
    guardedFrame f finv isZero enable s phase =
      (s, phase ^^ (enable && isZero (f s))) := by
  simp [guardedFrame, leftInv]

theorem guard_excludes_exact_chart_nonzero {R : Type} (r0 : R)
    (t : R → Bool) (h : t r0 = false) :
    (shear t (true, r0)).1 = true := by
  simp [shear, h]

theorem static_budget : 317958 + (36 - 2) = (317992 : Nat) := by decide

#print axioms shear_involutive
#print axioms guarded_frame_preserves_value
#print axioms guard_excludes_exact_chart_nonzero
#print axioms static_budget

end GVQCC
