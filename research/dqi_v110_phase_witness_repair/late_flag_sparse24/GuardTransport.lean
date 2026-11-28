import Std
namespace GVQCC

/-- Two suffix histories with equal available prefix but unequal final phase
exclude every correction depending only on the earlier prefix. -/
theorem no_early_only_if_future_matters (p q : Bool) (h : p ≠ q) :
    ¬ ∃ early : Bool, (p ^^ early) = false ∧ (q ^^ early) = false := by
  rintro ⟨e, hp, hq⟩
  cases p <;> cases q <;> cases e <;> simp_all

/-- A systematic linear shear retains the full pure recurrence payload. -/
def systematic {A R : Type} (add : A → A → A) (T : R → A) (a : A) (r : R) : A :=
  add a (T r)

theorem pure_ghost_no_false_zero {A R : Type}
    (add : A → A → A) (zero : A) (r0 : R) (T : R → A)
    (hz : T r0 = zero) (hr : ∀ a, add a zero = a) (a : A) (hn : a ≠ zero) :
    systematic add T a r0 ≠ zero := by
  simpa [systematic, hz, hr] using hn

theorem static_paid : 317958 + (24 - 2) = (317980 : Nat) := by decide

#print axioms no_early_only_if_future_matters
#print axioms pure_ghost_no_false_zero
#print axioms static_paid
end GVQCC
