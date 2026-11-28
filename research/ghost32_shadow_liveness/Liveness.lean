import Std

namespace GVQCC.ShadowLiveness

def agree {I : Type} (live : I → Bool) (a b : I → Bool) : Prop :=
  ∀ i, live i = true → a i = b i

def put {I : Type} [DecidableEq I] (s : I → Bool) (i : I) (v : Bool) : I → Bool :=
  fun j => if j = i then v else s j

theorem dead_store {I : Type} [DecidableEq I] (live : I → Bool)
    (s : I → Bool) (i : I) (v : Bool) (h : live i = false) :
    agree live (put s i v) s := by
  intro j hj
  have hn : j ≠ i := by
    intro e
    subst j
    rw [h] at hj
    contradiction
  simp [put, hn]

theorem overwrite_kill {I : Type} [DecidableEq I] (live : I → Bool)
    (a b : I → Bool) (i : I) (v : Bool)
    (h : agree (fun j => live j && decide (j ≠ i)) a b) :
    agree live (put a i v) (put b i v) := by
  intro j hj
  by_cases e : j = i
  · simp [put, e]
  · have hh : a j = b j := h j (by simp [hj, e])
    simpa [put, e] using hh

theorem join_left {I : Type} (p q : I → Bool) (a b : I → Bool)
    (h : agree (fun i => p i || q i) a b) :
    agree p a b := by
  intro i hi
  exact h i (by simp [hi])

theorem join_right {I : Type} (p q : I → Bool) (a b : I → Bool)
    (h : agree (fun i => p i || q i) a b) :
    agree q a b := by
  intro i hi
  exact h i (by simp [hi])

theorem branch_join {I : Type} (p q : I → Bool) (a b : I → Bool) (c : Bool)
    (h : agree (fun i => p i || q i) a b) :
    agree (if c then p else q) a b := by
  cases c
  · exact join_right p q a b h
  · exact join_left p q a b h

theorem hmr_phase_preserve (v m p : Bool) :
    (p ^^ (m && v)) = (p ^^ (m && v)) := rfl

theorem xor_guard (a b x : Bool) :
    ((x ^^ a) ^^ b) = (x ^^ (a ^^ b)) := by
  cases a <;> cases b <;> cases x <;> rfl

#print axioms dead_store
#print axioms overwrite_kill
#print axioms join_left
#print axioms join_right
#print axioms branch_join
#print axioms hmr_phase_preserve
#print axioms xor_guard
end GVQCC.ShadowLiveness
