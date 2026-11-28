import Mathlib

namespace GVQCC.ShortGuard

variable {K : Type*} [Field K]

/-- Distinct, nonzero physical poles; the first r moments suffice for r amplitudes.
    Hence on legal inputs (or their exactly restored values) 35 words suffice.
    No claim about arbitrary corrupted output states. -/
theorem first35_zero_iff {r : ℕ} (x a : Fin r → K)
    (hx : Function.Injective x) (hnz : ∀ k, x k ≠ 0) (hr : r ≤ 35) :
    (∀ j : Fin 35, ∑ k : Fin r, (a k * x k) * x k ^ j.val = 0) ↔ a = 0 := by
  constructor
  · intro h
    let incl : Fin r → Fin 35 := fun i => ⟨i.val, lt_of_lt_of_le i.isLt hr⟩
    have hz : (fun k => a k * x k) = 0 :=
      Matrix.eq_zero_of_forall_pow_sum_mul_pow_eq_zero hx (fun j => h (incl j))
    funext k
    have hk : a k * x k = 0 := congrFun hz k
    exact (mul_eq_zero.mp hk).resolve_right (hnz k)
  · intro h
    subst a
    simp

theorem zero_amplitude_all_moments {r : ℕ} (x a : Fin r → K)
    (h : a = 0) (j : ℕ) :
    (∑ k : Fin r, (a k * x k) * x k ^ j) = 0 := by
  subst a
  simp

/-- HMR debt of the group flag can be repaid only on actual outcome 1. -/
theorem conditional_group_debt (m a b : Bool) :
    ((m && (a && b)) ^^ (if m then a && b else false)) = false := by
  cases m <;> cases a <;> cases b <;> rfl

theorem zero_coin_no_debt (a b : Bool) :
    (false && (a && b)) = false := by rfl

theorem grouped_and_associative (a b c d : Bool) :
    ((a && b) && (c && d)) = (a && b && c && d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> rfl

theorem suffix_gate_count :
    30 * (14 - 1) + (30 - 2) + 30 * (14 - 2) = (778 : ℕ) := by decide

theorem suffix_static_saving : 1618 - 778 = (840 : ℕ) := by decide

#print axioms first35_zero_iff
#print axioms zero_amplitude_all_moments
#print axioms conditional_group_debt
#print axioms zero_coin_no_debt
#print axioms grouped_and_associative
#print axioms suffix_gate_count
#print axioms suffix_static_saving
end GVQCC.ShortGuard
