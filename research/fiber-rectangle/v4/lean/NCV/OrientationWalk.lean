import NCV.Tour
import NCV.Reduction
import Mathlib.GroupTheory.Perm.Cycle.Concrete

/-! Orient and forget orientations of simple cycles in the complete graph. -/
noncomputable section
namespace NCV.Tour
open NCV.Dimension NCV.Reduction Equiv SimpleGraph

/-- Undirected edges traced by the directed tour. -/
def forget (n : ℕ) (x : State) : Finset (K n).edgeSet := by
  classical
  exact Finset.univ.filter fun e => Sym2.lift (β := Prop)
    ⟨fun u v : Fin n => Hit x (u.val, v.val) ∨ Hit x (v.val, u.val),
      fun _ _ => propext or_comm⟩ e.val

variable {n j : ℕ} {x : State}

lemma mem_forget (x : State) (u v : Fin n) (h : s(u,v) ∈ (K n).edgeSet) :
    (⟨s(u,v),h⟩ : (K n).edgeSet) ∈ forget n x ↔
    Hit x (u.val,v.val) ∨ Hit x (v.val,u.val) := by
  simp [forget, Sym2.lift_mk]

private lemma walk_edges {u v : Fin n} (p : (K n).Walk u v) (e : Sym2 (Fin n)) :
    e ∈ p.edges ↔ ∃ i < p.length, e = s(p.getVert i,p.getVert (i+1)) := by
  induction p with
  | nil => simp
  | cons h p ih =>
    rw [Walk.edges_cons, List.mem_cons, ih, Walk.length_cons]
    constructor
    · rintro (rfl | ⟨i,hi,rfl⟩)
      · exact ⟨0, Nat.succ_pos _, by simp⟩
      · exact ⟨i+1, Nat.succ_lt_succ hi, by simp⟩
    · rintro ⟨_ | i,hi,rfl⟩
      · exact .inl (by simp)
      · exact .inr ⟨i, Nat.lt_of_succ_lt_succ hi, by simp⟩

private lemma forget_of_walk {a : Fin n} (p : (K n).Walk a a)
    (hh : ∀ u v : Fin n, Hit x (u.val,v.val) ↔
      ∃ i < p.length, p.getVert i = u ∧ p.getVert (i+1) = v) :
    forget n x = walkEdges p := by
  ext ⟨e,he⟩
  induction e using Sym2.inductionOn with
  | _ u v =>
    rw [mem_forget, mem_walkEdges, walk_edges, hh, hh]
    constructor
    · rintro (⟨i,hi,rfl,rfl⟩ | ⟨i,hi,rfl,rfl⟩)
      · exact ⟨i,hi,rfl⟩
      · exact ⟨i,hi,Sym2.eq_swap⟩
    · rintro ⟨i,hi,heq⟩
      rcases Sym2.eq_iff.mp heq with ⟨rfl,rfl⟩ | ⟨rfl,rfl⟩
      · exact .inl ⟨i,hi,rfl,rfl⟩
      · exact .inr ⟨i,hi,rfl,rfl⟩

private lemma cycle_of_inj {a : Fin n} (p : (K n).Walk a a) (hlen : 3 ≤ p.length)
    (hinj : ∀ i k : ℕ, i < p.length → k < p.length →
      p.getVert (i+1) = p.getVert (k+1) → i = k) : p.IsCycle := by
  cases p with
  | nil => simp at hlen
  | @cons u v _ h q =>
    simp only [Walk.length_cons, Walk.getVert_cons_succ, Nat.lt_succ_iff] at hinj
    rw [Walk.length_cons] at hlen
    rw [Walk.cons_isCycle_iff]
    refine ⟨(Walk.IsPath.getVert_injOn_iff q).mp (fun i hi k hk => hinj i k hi hk), ?_⟩
    intro hm
    obtain ⟨i,hi,he⟩ := (walk_edges q _).mp hm
    rcases Sym2.eq_iff.mp he with ⟨hu,hv⟩ | ⟨hu,hv⟩
    · have := hinj q.length i le_rfl hi.le ((q.getVert_length).trans hu)
      omega
    · have := hinj q.length (i+1) le_rfl hi ((q.getVert_length).trans hu)
      have := hinj 0 i (Nat.zero_le _) hi.le ((q.getVert_zero).trans hv)
      omega

private lemma exists_walk (f : ℕ → Fin n) (m : ℕ)
    (ha : ∀ i < m, (K n).Adj (f i) (f (i+1))) :
    ∃ p : (K n).Walk (f 0) (f m), p.length = m ∧ ∀ i ≤ m, p.getVert i = f i := by
  induction m generalizing f with
  | zero => exact ⟨.nil,rfl,by simp⟩
  | succ m ih =>
    obtain ⟨p,hp,hg⟩ := ih (fun i => f (i+1)) (fun i hi => ha (i+1) (Nat.succ_lt_succ hi))
    refine ⟨.cons (ha 0 (Nat.succ_pos m)) p, by simp [hp], ?_⟩
    rintro (_ | i) hi
    · simp
    · exact (Walk.getVert_cons_succ _ _).trans (hg i (Nat.le_of_succ_le_succ hi))

private lemma forget_of_steps {a : Fin n} (p : (K n).Walk a a)
    (hm : ∀ b : ℕ, b ∈ x.1 ↔ ∃ i < p.length, (p.getVert i).val = b)
    (hs : ∀ i < p.length, x.2 (p.getVert i).val = (p.getVert (i+1)).val) :
    forget n x = walkEdges p := by
  apply forget_of_walk
  intro u v
  constructor
  · rintro ⟨hu,hv⟩
    obtain ⟨i, hi, he⟩ := (hm _).mp hu
    exact ⟨i,hi,Fin.ext he,Fin.ext ((hs i hi).symm.trans ((congrArg x.2 he).trans hv))⟩
  · rintro ⟨i,hi,rfl,rfl⟩
    exact ⟨(hm _).mpr ⟨i, hi, rfl⟩,hs i hi⟩

lemma tour_step_ne (hj : 3 ≤ j) (hx : x ∈ tours (Finset.range n) ∅ j)
    {i : ℕ} (hi : i ∈ x.1) : x.2 i ≠ i := by
  intro heq
  have hc := hx.2.2.1
  exact Nat.not_dvd_of_pos_of_lt (by decide : 0 < 1) (by omega : 1 < x.1.card)
    ((hx.2.2.2.1.pow_apply_eq hi).mp (by simpa using heq))

lemma tour_step2_ne (hj : 3 ≤ j) (hx : x ∈ tours (Finset.range n) ∅ j)
    {i : ℕ} (hi : i ∈ x.1) : x.2 (x.2 i) ≠ i := by
  intro heq
  have hc := hx.2.2.1
  exact Nat.not_dvd_of_pos_of_lt (by decide : 0 < 2) (by omega : 2 < x.1.card)
    ((hx.2.2.2.1.pow_apply_eq hi).mp (by simpa only [pow_two, Perm.mul_apply] using heq))

lemma tour_pow_mem {A M : Finset ℕ} (hx : x ∈ tours A M j) {a : ℕ} (ha : a ∈ x.1)
    (i : ℕ) : (x.2 ^ i) a ∈ x.1 := by
  induction i with
  | zero => simpa using ha
  | succ i ih =>
    rw [pow_succ', Perm.mul_apply]
    exact hx.2.2.2.1.apply_mem_iff.mpr ih

/-- Reading the powers of the permutation from any chosen start gives a simple cycle. -/
theorem forget_mem (hj : 3 ≤ j) (hx : x ∈ tours (Finset.range n) ∅ j) :
    forget n x ∈ (cycles (K n)).filter (fun C => C.card = j) := by
  have hc := hx.2.2.1
  have hp := hx.2.2.2.1
  obtain ⟨a,ha⟩ := Finset.card_pos.mp (by omega : 0 < x.1.card)
  have hm := tour_pow_mem hx ha
  let f : ℕ → Fin n := fun i => ⟨(x.2 ^ i) a, Finset.mem_range.mp (hx.1 (hm i))⟩
  have hs (i : ℕ) : (f (i+1)).val = x.2 (f i).val := by
    simp only [f, pow_succ', Perm.mul_apply]
  have hclose : f j = f 0 := by
    apply Fin.ext
    simpa only [f, hc, pow_zero, Perm.one_apply] using hp.pow_card_apply ha
  obtain ⟨q,hq,hg⟩ := exists_walk f j (fun i _ => by
    rw [top_adj]
    intro he
    exact tour_step_ne hj hx (hm i) ((hs i).symm.trans (congrArg Fin.val he.symm)))
  let p := q.copy rfl hclose
  have hl : p.length = j := (Walk.length_copy _ _ _).trans hq
  have hv (i : ℕ) (hi : i ≤ j) : (p.getVert i).val = (x.2 ^ i) a := by
    simp only [p, Walk.getVert_copy, hg i hi, f]
  have hcy : p.IsCycle := by
    apply cycle_of_inj _ (hl.symm ▸ hj)
    intro i k hi hk he
    have heq := congrArg Fin.val he
    rw [hv (i+1) (by omega), hv (k+1) (by omega), pow_succ', pow_succ',
      Perm.mul_apply, Perm.mul_apply, EmbeddingLike.apply_eq_iff_eq] at heq
    exact ((hp.pow_apply_eq_pow_apply ha).mp heq).eq_of_lt_of_lt (by omega) (by omega)
  have he : forget n x = walkEdges p := by
    apply forget_of_steps
    · intro b
      constructor
      · intro hb
        obtain ⟨i, hi, he⟩ := hp.exists_pow_eq ha hb
        exact ⟨i, by omega, (hv i (by omega)).trans he⟩
      · rintro ⟨i,hi,rfl⟩
        rw [hv i (by omega)]
        exact hm i
    · intro i hi
      rw [hv i (by omega), hv (i+1) (by omega), pow_succ', Perm.mul_apply]
  rw [he, Finset.mem_filter, walkEdges_card hcy]
  exact ⟨(mem_cycles _).mpr ⟨_,p,hcy,rfl⟩, hl⟩

/-- Read one orientation of a graph cycle by taking the successor permutation
of its list of vertices, omitting the repeated final vertex. -/
theorem exists_forget {C : Finset (K n).edgeSet}
    (hC : C ∈ (cycles (K n)).filter (fun D => D.card = j)) :
    ∃ x ∈ tours (Finset.range n) ∅ j, forget n x = C := by
  obtain ⟨hC,hj⟩ := Finset.mem_filter.mp hC
  obtain ⟨a,p,hp,rfl⟩ := (mem_cycles _).mp hC
  rw [walkEdges_card hp] at hj
  let l := (List.range p.length).map (fun i => (p.getVert i).val)
  have hl : l.length = p.length := by simp [l]
  have h3 := hp.three_le_length
  have hd : l.Nodup := by
    refine List.Nodup.map_on ?_ List.nodup_range
    intro i hi k hk he
    rw [List.mem_range] at hi hk
    exact hp.getVert_injOn' (by change i ≤ _; omega) (by change k ≤ _; omega) (Fin.ext he)
  have hm (b : ℕ) : b ∈ l.toFinset ↔ ∃ i < p.length, (p.getVert i).val = b := by
    simp [l]
  refine ⟨(l.toFinset,l.formPerm), ⟨?_, Finset.empty_subset _, ?_, ?_, ?_⟩, ?_⟩
  · intro b hb
    obtain ⟨i,_,rfl⟩ := (hm _).mp hb
    exact Finset.mem_range.mpr (p.getVert i).isLt
  · exact (List.toFinset_card_of_nodup hd).trans (hl.trans hj)
  · have hcy := (List.isCycle_formPerm hd (by omega)).isCycleOn
    rw [List.support_formPerm_of_nodup' l hd (by
      intro b he
      have := congrArg List.length he
      simp only [List.length_singleton] at this
      omega)] at hcy
    exact hcy
  · intro b hb
    exact List.formPerm_apply_of_not_mem (fun hm => hb (List.mem_toFinset.mpr hm))
  · apply forget_of_steps _ hm
    intro i hi
    change l.formPerm (p.getVert i).val = (p.getVert (i+1)).val
    have hstep := List.formPerm_apply_getElem l hd i (by omega)
    simp only [l, List.length_map, List.length_range, List.getElem_map, List.getElem_range] at hstep
    rw [hstep]
    by_cases he : i+1 = p.length
    · simp [he]
    · rw [Nat.mod_eq_of_lt (by omega : i+1 < p.length)]

end NCV.Tour
