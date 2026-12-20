import NCV.Polynomial
import NCV.TourCount
import Mathlib.Algebra.BigOperators.Ring.Finset

/-! Correctness of the directed deletion–contraction algorithm. Keeping one vertex
on the contracted cycle handles the case of closing a path without a separate
exceptional coefficient in the graph definition. -/
namespace NCV.Tour
open Equiv Finset

def Within (A : Finset ℕ) (g : List Arc) : Prop := ∀ e ∈ g, e.1 ∈ A ∧ e.2 ∈ A

lemma minor_within {a b : ℕ} {g : List Arc} {A : Finset ℕ}
    (hg : Within A g) (hb : b ∈ A) (hne : a ≠ b) :
    Within (A.erase a) (g.filterMap (adjust a b)) := by
  intro e he
  obtain ⟨⟨u,v⟩, hi, ho⟩ := List.mem_filterMap.mp he
  obtain ⟨hu,hv⟩ := hg _ hi
  simp only [adjust] at ho
  split at ho
  · contradiction
  · next h =>
    have hu' : u ≠ a := fun h' => h (.inl h')
    have := Option.some.inj ho
    subst e
    refine ⟨mem_erase.mpr ⟨hu', hu⟩, ?_⟩
    by_cases hv' : v = a
    · simp [hv', hne.symm, hb]
    · change (if v = a then b else v) ∈ A.erase a; rw [if_neg hv']; exact mem_erase.mpr ⟨hv',hv⟩

lemma wt_cons (x : State) (e : Arc) (g : List Arc) :
    wt x (e::g) = (if Hit x e then (-1 : ℤ) else 1) * wt x g := by
  simp [wt]

lemma scalar_cons (a b : ℕ) (e : Arc) (g : List Arc) :
    scalar a b (e::g) = (if e = (a,b) then (-1 : ℤ) else 1) * scalar a b g := by
  simp [scalar]

lemma hit_minor {x : State} {a b u v : ℕ} (hu : u ≠ a) (hv : v ≠ b) :
    Hit x (u,v) ↔ Hit (cut a b x) (u, if v = a then b else v) := by
  have hs : swap a b v = if v = a then b else v := by simp [swap_apply_def, hv]
  simp only [Hit, cut, mem_erase, hu, ne_eq, not_false_eq_true, true_and,
    Perm.mul_apply, ← hs, Equiv.apply_eq_iff_eq]

/-- After forcing a→b, other arcs leaving a or entering b cannot occur.
A repeated a→b contributes a constant factor. Arcs entering a are retargeted to b. -/
lemma wt_cut {x : State} {a b : ℕ} (h : Hit x (a,b)) (g : List Arc) :
    wt x g = scalar a b g * wt (cut a b x) (g.filterMap (adjust a b)) := by
  obtain ⟨ha, hab⟩ := h
  change a ∈ x.1 at ha
  change x.2 a = b at hab
  induction g with
  | nil => simp [wt,scalar]
  | cons e g ih =>
    rcases e with ⟨u,v⟩
    rw [wt_cons, scalar_cons, ih, List.filterMap_cons]
    by_cases hu : u = a
    · subst u
      simp [adjust,Hit,ha,hab,eq_comm (a := b),mul_assoc]
    by_cases hv : v = b
    · subst v
      have hnb : x.2 u ≠ b := by rw [← hab]; exact x.2.injective.ne hu
      simp [adjust, Hit, hnb, hu]
    simp only [adjust, if_neg (show ¬ (u = a ∨ v = b) from not_or.mpr ⟨hu,hv⟩),
      wt_cons, if_neg (show (u,v) ≠ (a,b) from fun h => hu (congrArg Prod.fst h)), one_mul]
    rw [if_congr (hit_minor (x := x) (b := b) hu hv) rfl rfl]
    ring

lemma singleton_of_loop {x : State} {a : ℕ} {A M : Finset ℕ} {j : ℕ}
    (h : Valid A M j x) (hit : Hit x (a,a)) :
    x = ({a}, 1) ∧ j = 1 ∧ M ⊆ ({a} : Finset ℕ) := by
  obtain ⟨ha,fix⟩ := hit
  change a ∈ x.1 at ha
  change x.2 a = a at fix
  have he : x.1 = {a} := by
    apply Finset.eq_singleton_iff_unique_mem.mpr
    refine ⟨ha, ?_⟩
    intro i hi
    by_contra ne
    exact h.2.2.2.1.apply_ne ⟨i,hi,a,ha,ne⟩ ha fix
  have hp : x.2 = 1 := by
    apply Equiv.ext
    intro i
    by_cases hi : i = a
    · subst i; exact fix
    · exact h.2.2.2.2 i (by simp [he, hi])
  exact ⟨Prod.ext he hp, by rw [← h.2.2.1, he, card_singleton], he ▸ h.2.1⟩

lemma singleton_wt (a : ℕ) (g : List Arc) : wt ({a},1) g = scalar a a g := by
  induction g with
  | nil => simp [wt,scalar]
  | cons e g ih =>
    rcases e with ⟨u,v⟩
    rw [wt_cons,scalar_cons,ih]
    by_cases hu : u = a
    · subst u; simp [Hit, eq_comm (a := a)]
    · simp [Hit, hu]

noncomputable def restricted (A M : Finset ℕ) (j : ℕ) (e : Arc) (g : List Arc) : ℤ :=
  ∑ x ∈ (space A M j).filter (fun x => Hit x e), wt x g

lemma total_split (A M : Finset ℕ) (j : ℕ) (e : Arc) (g : List Arc) :
    total A M j (e::g) = total A M j g + -2 * restricted A M j e g := by
  unfold total restricted
  rw [sum_filter, mul_sum, ← sum_add_distrib]
  apply sum_congr rfl
  intro x _
  rw [wt_cons]
  split <;> ring

lemma restricted_loop {A M : Finset ℕ} {a : ℕ} (j : ℕ) (g : List Arc) (ha : a ∈ A) :
    -2 * restricted A M j (a,a) g = if j = 1 then loopTerm a M g else 0 := by
  let t := (space A M j).filter (fun x => Hit x (a,a))
  have hx {x} (h : x ∈ t) := singleton_of_loop (mem_space.mp (mem_filter.mp h).1) (mem_filter.mp h).2
  change -2 * (∑ x ∈ t, wt x g) = _
  by_cases h : j = 1 ∧ M ⊆ ({a} : Finset ℕ)
  · have ht : t = {({a}, 1)} := by
      apply Finset.eq_singleton_iff_unique_mem.mpr
      refine ⟨?_, fun _ hm => (hx hm).1⟩
      simp [t, Valid, Good, ha, h.1, h.2, Hit]
    rw [ht, sum_singleton, singleton_wt, if_pos h.1, loopTerm, if_pos h.2]
  · have ht : t = ∅ := eq_empty_of_forall_not_mem (fun _ hm => h (hx hm).2)
    rw [ht, sum_empty, mul_zero]
    by_cases hj : j = 1
    · simp [hj, loopTerm, show ¬M ⊆ ({a} : Finset ℕ) from fun hM => h ⟨hj,hM⟩]
    · simp [hj]

lemma restricted_one (A M : Finset ℕ) {a b : ℕ} (g : List Arc) (h : a ≠ b) :
    restricted A M 1 (a,b) g = 0 := by
  unfold restricted
  apply Finset.sum_eq_zero
  intro x hx
  obtain ⟨ht, ha, hab⟩ := mem_filter.mp hx
  obtain ⟨_,_,hc,hp⟩ := mem_space.mp ht
  have he : x.1 = {a} := by
    obtain ⟨u, hu⟩ := card_eq_one.mp hc
    change a ∈ x.1 at ha
    rw [hu, mem_singleton] at ha
    rwa [ha]
  have hf := hp.1
  rw [he, coe_singleton, Equiv.Perm.isCycleOn_singleton] at hf
  exact (h (hf.symm.trans hab)).elim

lemma restricted_cut {A M : Finset ℕ} {a b j : ℕ} (ha : a ∈ A) (hb : b ∈ A)
    (hne : a ≠ b) (hj : 2 ≤ j) (g : List Arc) :
    restricted A M j (a,b) g = scalar a b g *
      total (A.erase a) (insert b (M.erase a)) (j-1) (g.filterMap (adjust a b)) := by
  let U := (space A M j).filter (fun x => Hit x (a,b))
  let V := space (A.erase a) (insert b (M.erase a)) (j-1)
  have hbij : Set.BijOn (cut a b) (U : Set State) V := by
    have hu : (U : Set State) = {x | Valid A M j x ∧ Hit x (a,b)} := by ext; simp [U]
    rw [hu]
    simpa only [V,space,Set.Finite.coe_toFinset] using contract_bij A M j a b ha hb hne hj
  unfold restricted total
  rw [mul_sum]
  exact sum_nbij (cut a b) (fun x h => hbij.mapsTo h) hbij.injOn hbij.surjOn
    (fun x h => wt_cut (mem_filter.mp h).2 g)

lemma empty_total (A M : Finset ℕ) {j : ℕ} (hM : M ⊆ A) (hj : 1 ≤ j) :
    total A M j [] = base A.card j M.card := by
  have hc : (space A M j).card = (tours A M j).ncard := by
    rw [Set.ncard_eq_toFinset_card _ (tours_finite A M j)]; rfl
  simp only [total,wt,List.map_nil,List.prod_nil,sum_const,nsmul_eq_mul, mul_one, hc,
    tours_count A M j hM hj,base]
  split <;> simp

/-- Correctness for every allowed set, mandatory set, positive length, and list
of directed sign changes. The list need not consist of distinct arcs. -/
theorem eval_poly (fuel : ℕ) (A M : Finset ℕ) (j : ℕ) (g : List Arc)
    (hf : g.length ≤ fuel) (hM : M ⊆ A) (hg : Within A g) (hj : 1 ≤ j) :
    total A M j g = eval (poly fuel M g) A.card j := by
  induction fuel generalizing A M g j with
  | zero =>
    have hempty : g = [] := List.eq_nil_of_length_eq_zero (by omega)
    subst g
    rw [empty_total A M hM hj]
    obtain _|j := j
    · omega
    simp [poly,eval]
  | succ fuel ih =>
    rcases g with _|⟨⟨a,b⟩,g⟩
    · rw [empty_total A M hM hj]
      obtain _|j := j
      · omega
      simp [poly,eval]
    obtain ⟨ha,hb⟩ := hg (a,b) (by simp)
    have hrest : Within A g := fun e he => hg e (List.mem_cons_of_mem _ he)
    have hlen : g.length ≤ fuel := Nat.le_of_succ_le_succ hf
    rw [total_split, ih A M j g hlen hM hrest hj, poly, eval_add]
    congr 1
    split
    · next h =>
      subst b
      rw [restricted_loop j g ha]
      cases j with
      | zero => omega
      | succ j => simp [eval,dot]
    · next h =>
      rcases j with _|j
      · omega
      rw [eval]
      cases j with
      | zero => simp [restricted_one A M g h, dot]
      | succ j =>
        rw [restricted_cut ha hb h (by omega) g, eval_scale]
        have sub : insert b (M.erase a) ⊆ A.erase a :=
          insert_subset (mem_erase.mpr ⟨Ne.symm h,hb⟩) (erase_subset_erase a hM)
        rw [ih _ _ _ _ ((List.length_filterMap_le _ _).trans hlen) sub (minor_within hrest hb h) (by omega),
          card_erase_of_mem ha]
        simp [dot, mul_assoc]

theorem eval_expansion {g : List Arc} {n j : ℕ}
    (hw : Within (range n) (arcs g)) (hj : 1 ≤ j) :
    total (range n) ∅ j (arcs g) = eval (expansion g) n j := by
  simpa only [expansion, card_range] using eval_poly (arcs g).length (range n) ∅ j (arcs g)
    (le_refl _) (empty_subset _) hw hj
end NCV.Tour
