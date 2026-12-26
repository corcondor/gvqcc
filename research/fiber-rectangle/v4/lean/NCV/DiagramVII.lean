import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.List.Nodup
import Mathlib.Data.List.Chain
import Mathlib.Algebra.Group.Even
import Mathlib.Data.Nat.Choose.Bounds
import Mathlib.Data.Fintype.BigOperators

/-!
# Defect in diagrams of paired paths

Count outside labels with multiplicity, charging each pair to its first
branch. This is a finite combinatorial argument. It does not count the
encodings of runs or prove a probabilistic moment bound.
-/

namespace NCV.DiagramVII
open Finset

variable {V ι : Type*}

/-- The excess above two visits per outside label. -/
def defect (S : Finset V) (r : V → ℕ) := ∑ x ∈ S, (r x - 2)

/-- Number of visits to labels of multiplicity at least three. -/
def highSlots (S : Finset V) (r : V → ℕ) := ∑ x ∈ S with 3 ≤ r x, r x

/-- A label of multiplicity three can take only one charge. At higher
multiplicities each charge consumes two visits. These two facts give one
whole unit of defect per pair, not merely two thirds of a unit. -/
theorem incidence_bounds {S : Finset V} {r charge : V → ℕ} {p : ℕ}
    (hmin : ∀ x ∈ S, 2 ≤ r x) (htotal : ∑ x ∈ S, charge x = p)
    (hhigh : ∀ x ∈ S, 0 < charge x → 3 ≤ r x)
    (hcap : ∀ x ∈ S, 2 * charge x ≤ r x) :
    p ≤ defect S r ∧ highSlots S r ≤ 3 * defect S r ∧
    ∑ x ∈ S, r x = 2 * S.card + defect S r := by
  unfold defect highSlots
  refine ⟨?_, ?_, ?_⟩
  · rw [← htotal]
    exact sum_le_sum fun x hx => by
      have := hhigh x hx
      have := hcap x hx
      omega
  · rw [sum_filter, mul_sum]
    exact sum_le_sum fun x _ => by split <;> omega
  · calc
      _ = ∑ x ∈ S, (2 + (r x - 2)) := sum_congr rfl fun x hx => by
        have := hmin x hx
        omega
      _ = _ := by rw [sum_add_distrib, sum_const, Nat.nsmul_eq_mul, Nat.mul_comm]

/-- Thus `H = 2h + d`, where `h` counts distinct high labels. -/
theorem highSlots_eq (S : Finset V) (r : V → ℕ) :
    highSlots S r = 2 * #{x ∈ S | 3 ≤ r x} + defect S r := by
  unfold highSlots defect
  rw [sum_filter, card_eq_sum_ones, sum_filter, mul_sum, ← sum_add_distrib]
  refine sum_congr rfl fun x _ => ?_
  by_cases h : 3 ≤ r x <;> simp only [h, if_true, if_false] <;> omega

/-- Only the final vertex belongs to the core. -/
inductive ToCore (core : V → Prop) : List V → Prop
  | last {x} : core x → ToCore core [x]
  | step {x y rest} : ¬ core x → ToCore core (y :: rest) → ToCore core (x :: y :: rest)

/-- `pre` contains the common prefix strictly before the branching vertex. -/
def Branch (P Q : List V) (x : V) : Prop :=
  ∃ (pre : List V) (y z : V) (l r : List V),
    P = pre ++ x :: y :: l ∧ Q = pre ++ x :: z :: r ∧ y ≠ z

variable {core : V → Prop} {P Q : List V} {x y : V}

/-- Neither path can end strictly before the other along a common prefix. -/
theorem first_branch {a : V} {l r : List V} (hl : ToCore core (a :: l))
    (hr : ToCore core (a :: r)) (hne : a :: l ≠ a :: r) :
    ∃ x, ¬ core x ∧ Branch (a :: l) (a :: r) x := by
  induction l generalizing a r with
  | nil =>
    cases hl with
    | last ha =>
      cases hr with
      | last => exact (hne rfl).elim
      | step h _ => exact (h ha).elim
  | cons b l ih =>
    cases hl with
    | step ha hl =>
      cases hr with
      | last h => exact (ha h).elim
      | @step _ c r _ hr =>
        by_cases h : b = c
        · subst c
          obtain ⟨x, hx, pre, y, z, s, t, hs, ht, hne'⟩ :=
            ih hl hr (fun e => hne (congrArg (List.cons a) e))
          exact ⟨x, hx, a :: pre, y, z, s, t, congrArg (List.cons a) hs,
            congrArg (List.cons a) ht, hne'⟩
        · exact ⟨a, ha, [], b, c, l, r, rfl, rfl, h⟩

/-- Undirected edge occurrence in a list. Each simple path uses an edge at most once. -/
def Uses (x y : V) : List V → Prop
  | [] => False
  | [_] => False
  | a :: b :: t => (a = x ∧ b = y) ∨ (a = y ∧ b = x) ∨ Uses x y (b :: t)

theorem Uses.symm (h : Uses x y P) : Uses y x P := by
  induction P with
  | nil => exact h.elim
  | cons a t ih =>
    cases t with
    | nil => exact h.elim
    | cons b t =>
      rcases h with h | h | h
      · exact Or.inr (Or.inl h)
      · exact Or.inl h
      · exact Or.inr (Or.inr (ih h))

theorem Uses.mem (h : Uses x y P) : x ∈ P := by
  induction P with
  | nil => exact h.elim
  | cons a t ih =>
    cases t with
    | nil => exact h.elim
    | cons b t =>
      rcases h with ⟨rfl, _⟩ | ⟨_, rfl⟩ | h
      · simp
      · simp
      · exact List.mem_cons_of_mem _ (ih h)

private theorem uses_append (pre l : List V) : Uses x y (pre ++ x :: y :: l) := by
  induction pre with
  | nil => exact Or.inl ⟨rfl, rfl⟩
  | cons a t ih =>
    cases t <;> exact Or.inr (Or.inr ih)

private theorem Uses.split (h : Uses x y P) :
    ∃ pre t, P = pre ++ x :: y :: t ∨ P = pre ++ y :: x :: t := by
  induction P with
  | nil => exact h.elim
  | cons a l ih =>
    cases l with
    | nil => exact h.elim
    | cons b t =>
      rcases h with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | he
      · exact ⟨[], t, Or.inl rfl⟩
      · exact ⟨[], t, Or.inr rfl⟩
      · obtain ⟨pre, s, hs⟩ := ih he
        exact ⟨a :: pre, s, hs.imp (congrArg (List.cons a)) (congrArg (List.cons a))⟩

private theorem Uses.reverse (h : Uses x y P) : Uses x y P.reverse := by
  obtain ⟨pre, t, e | e⟩ := h.split
  · rw [e]
    simpa using (uses_append (x := y) (y := x) t.reverse pre.reverse).symm
  · rw [e]
    simpa using (uses_append (x := x) (y := y) t.reverse pre.reverse)

private theorem Uses.strip {a : V} {pre t : List V} (h : Uses x y (pre ++ a :: t))
    (hx : x ∉ pre) (ha : x ≠ a) : Uses x y (a :: t) := by
  induction pre with
  | nil => exact h
  | cons b s ih =>
    simp only [List.mem_cons, not_or] at hx
    apply ih _ hx.2
    cases s with
    | nil =>
      rcases h with ⟨e, _⟩ | ⟨_, e⟩ | h
      · exact (hx.1 e.symm).elim
      · exact (ha e.symm).elim
      · exact h
    | cons c s =>
      rcases h with ⟨e, _⟩ | ⟨_, e⟩ | h
      · exact (hx.1 e.symm).elim
      · exact (hx.2 (List.mem_cons.mpr (Or.inl e.symm))).elim
      · exact h

/-- With orientation fixed by the first edge, a simple chain of edges of
`Q` cannot turn back or skip vertices. -/
private theorem chain_suffix {t pre r : List V} (he : Q = pre ++ x :: y :: r)
    (hn : Q.Nodup) (hs : (x :: y :: t).Nodup)
    (hc : List.Chain (fun a b => Uses a b Q) y t) : ∃ s, r = t ++ s := by
  induction t generalizing x y pre r with
  | nil => exact ⟨r, rfl⟩
  | cons z t ih =>
    obtain ⟨hu, hc⟩ := List.chain_cons.mp hc
    have hn' : (pre ++ x :: y :: r).Nodup := he ▸ hn
    have hxy : x ≠ y := fun e => (List.nodup_cons.mp hs).1 (by simp [e])
    have hxz : x ≠ z := fun e => (List.nodup_cons.mp hs).1 (by simp [e])
    have hyz : y ≠ z := fun e => (List.nodup_cons.mp hs.of_cons).1 (by simp [e])
    have hny : y ∉ r := (List.nodup_cons.mp hn'.of_append_right.of_cons).1
    rw [he] at hu
    have hb := hu.strip (fun e => List.disjoint_of_nodup_append hn' e (by simp)) hxy.symm
    have htail : Uses y z (y :: r) := by
      rcases hb with ⟨e, _⟩ | ⟨e, _⟩ | h
      · exact (hxy e).elim
      · exact (hxz e).elim
      · exact h
    obtain ⟨r', rfl⟩ : ∃ r', r = z :: r' := by
      cases r with
      | nil => exact htail.elim
      | cons b r =>
        rcases htail with ⟨_, rfl⟩ | ⟨e, _⟩ | h
        · exact ⟨r, rfl⟩
        · exact (hyz e).elim
        · exact (hny h.mem).elim
    obtain ⟨s, e⟩ := ih (pre := pre ++ [x]) (x := y) (r := r') (by simpa using he)
      hs.of_cons hc
    exact ⟨s, congrArg (List.cons z) e⟩

private theorem chain_reverse {t : List V} (hc : List.Chain (fun a b => Uses a b Q) x t) :
    List.Chain (fun a b => Uses a b Q.reverse) x t := by
  induction hc with
  | nil => exact .nil
  | cons edge _ ih => exact .cons edge.reverse ih

/-- An undirected simple chain in a simple path occurs contiguously, in one
of the two possible orientations. -/
theorem chain_infix {t : List V} (hn : Q.Nodup) (hs : (x :: t).Nodup) (hx : x ∈ Q)
    (hc : List.Chain (fun a b => Uses a b Q) x t) :
    List.IsInfix (x :: t) Q ∨ List.IsInfix (x :: t).reverse Q := by
  cases t with
  | nil =>
    obtain ⟨pre, s, rfl⟩ := List.mem_iff_append.mp hx
    exact Or.inl ⟨pre, s, by simp⟩
  | cons y t =>
    obtain ⟨hu, hc⟩ := List.chain_cons.mp hc
    obtain ⟨pre, r, he | he⟩ := hu.split
    · obtain ⟨s, e⟩ := chain_suffix he hn hs hc
      exact Or.inl ⟨pre, s, by simp [he, e]⟩
    · have hrev : Q.reverse = r.reverse ++ x :: y :: pre.reverse := by simp [he]
      obtain ⟨s, e⟩ := chain_suffix hrev (List.nodup_reverse.mpr hn) hs (chain_reverse hc)
      have hsub : List.IsInfix (x :: y :: t) Q.reverse := ⟨r.reverse, s, by simp [hrev, e]⟩
      exact Or.inr (by simpa using hsub.reverse)

private theorem not_uses_append {pre l : List V} {z : V} (hx : x ∉ pre) (hy : y ∉ pre)
    (ht : x ∉ z :: l) (hne : y ≠ z) : ¬ Uses x y (pre ++ x :: z :: l) := by
  induction pre with
  | nil =>
    rintro (⟨_, e⟩ | ⟨_, e⟩ | h)
    · exact hne e.symm
    · exact ht (by simp [e])
    · exact ht h.mem
  | cons a t ih =>
    simp only [List.mem_cons, not_or] at hx hy
    have h := ih hx.2 hy.2
    cases t <;> simp only [List.cons_append, List.nil_append, Uses] at * <;>
      simp_all [Ne.symm hx.1, Ne.symm hy.1]

/-- At a branch of two simple paths, some edge at `x` occurs on the left
but not on the right, even when edges are read without orientation. -/
theorem Branch.separates (h : Branch P Q x) (hp : P.Nodup) (hq : Q.Nodup) :
    x ∈ P ∧ x ∈ Q ∧ ∃ y, Uses x y P ∧ ¬ Uses x y Q := by
  obtain ⟨pre, y, z, s, t, rfl, rfl, hne⟩ := h
  have hd := List.disjoint_of_nodup_append hp
  refine ⟨by simp, by simp, y, uses_append _ _, ?_⟩
  exact not_uses_append (fun e => hd e (by simp)) (fun e => hd e (by simp))
    (List.nodup_cons.mp hq.of_append_right).1 hne

private theorem ToCore.has_edge (h : ToCore core P) (hout : ¬ core x) (hx : x ∈ P) :
    ∃ y, Uses x y P := by
  induction h with
  | last h =>
    simp only [List.mem_singleton] at hx
    exact (hout (hx.symm ▸ h)).elim
  | @step a b t _ _ ih =>
    rcases List.mem_cons.mp hx with rfl | he
    · exact ⟨b, Or.inl ⟨rfl, rfl⟩⟩
    · obtain ⟨y, hy⟩ := ih he
      exact ⟨y, Or.inr (Or.inr hy)⟩

open scoped Classical

variable [Fintype ι] (L R : ι → List V)

/-- Count each path in each pair separately, even if paths in different
pairs happen to agree. -/
noncomputable def tally (test : List V → Prop) : ℕ :=
  ∑ i, ((if test (L i) then 1 else 0) + (if test (R i) then 1 else 0))

/-- On simple paths this counts precisely the slots with label `x`. -/
noncomputable def visits (x : V) := tally L R (fun l => x ∈ l)

/-- Parity only needs to be assumed for edges incident to outside vertices. -/
def EdgeEven (core : V → Prop) :=
  ∀ x, ¬ core x → ∀ y, Even (tally L R (Uses x y))

variable {L R}

private theorem EdgeEven.two (h : EdgeEven L R core) (hx : ¬ core x) {i : ι}
    (hu : Uses x y (L i) ∨ Uses x y (R i)) : 2 ≤ tally L R (Uses x y) := by
  have hp : 0 < tally L R (Uses x y) := by
    refine sum_pos' (fun _ _ => Nat.zero_le _) ⟨i, mem_univ _, ?_⟩
    rcases hu with h | h <;> simp [h]
  obtain ⟨n, hn⟩ := h x hx y
  omega

private theorem edge_le_visit (x y : V) (l : List V) :
    (if Uses x y l then 1 else 0 : ℕ) ≤ @ite ℕ (x ∈ l) (Classical.propDecidable _) 1 0 := by
  by_cases h : Uses x y l
  · simp [h, h.mem]
  · simp [h]

/-- A path present in at least one of the pairs. -/
def Occurs (L R : ι → List V) (P : List V) := ∃ i, L i = P ∨ R i = P

/-- A missing incidence gives a visit in addition to the two or more uses
forced by evenness. The two paths need not belong to the same pair. -/
theorem EdgeEven.missed_high (h : EdgeEven L R core) (hx : ¬ core x)
    (hp : Occurs L R P) (hq : Occurs L R Q) (hu : Uses x y P)
    (hm : x ∈ Q) (hn : ¬ Uses x y Q) : 3 ≤ visits L R x := by
  obtain ⟨i, hi⟩ := hp
  have htwo := h.two (i := i) (y := y) hx (by
    rcases hi with e | e
    · exact Or.inl (e.symm ▸ hu)
    · exact Or.inr (e.symm ▸ hu))
  obtain ⟨k, hk⟩ := hq
  have hlt : tally L R (Uses x y) < visits L R x := by
    refine sum_lt_sum (fun j _ => Nat.add_le_add (edge_le_visit x y (L j))
      (edge_le_visit x y (R j))) ⟨k, mem_univ _, ?_⟩
    rcases hk with rfl | rfl
    · exact Nat.add_lt_add_of_lt_of_le (by simp [hm, hn]) (edge_le_visit x y (R k))
    · exact Nat.add_lt_add_of_le_of_lt (edge_le_visit x y (L k)) (by simp [hm, hn])
  omega

/-- At the divergence, one path misses an incident edge used by its partner. -/
theorem EdgeEven.branch_high (h : EdgeEven L R core) (hx : ¬ core x) {i : ι}
    (hb : Branch (L i) (R i) x) (hl : (L i).Nodup) (hr : (R i).Nodup) :
    3 ≤ visits L R x := by
  obtain ⟨_, hrx, y, hy, hn⟩ := hb.separates hl hr
  exact h.missed_high hx ⟨i, Or.inl rfl⟩ ⟨i, Or.inr rfl⟩ hy hrx hn

/-- Every path through a doubleton has all its incident edges. -/
theorem EdgeEven.doubleton (h : EdgeEven L R core) (hx : ¬ core x)
    (htwo : visits L R x = 2) (hp : Occurs L R P) (hq : Occurs L R Q)
    (hu : Uses x y P) (hm : x ∈ Q) : Uses x y Q := by
  by_contra hn
  have := h.missed_high hx hp hq hu hm hn
  omega

/-- Propagate edge agreement along an entire chain of doubletons, including
its final edge into a possibly marked label. The conclusion concerns
undirected edges, not a count of oriented run encodings. -/
theorem EdgeEven.propagate (h : EdgeEven L R core) (hp : Occurs L R P) (hq : Occurs L R Q)
    (hm : x ∈ Q) {t : List V}
    (hc : List.Chain (fun a b => ¬ core a ∧ visits L R a = 2 ∧ Uses a b P) x t) :
    List.Chain (fun a b => Uses a b Q) x t := by
  induction hc with
  | nil => exact .nil
  | cons edge _ ih =>
    have hu := h.doubleton edge.1 edge.2.1 hp hq edge.2.2 hm
    exact .cons hu (ih hu.symm.mem)

/-- A nonempty run of doubletons bracketed by two vertices (not required to
be doubletons) recurs, including both brackets and up to reversal, in every
simple path through its first doubleton. This is a local statement: it does
not select a global matching or bound the number of such matchings. -/
theorem EdgeEven.run_infix (h : EdgeEven L R core) (hp : Occurs L R P) (hq : Occurs L R Q)
    {a : V} {t : List V} (hn : Q.Nodup) (hs : (a :: x :: y :: t).Nodup)
    (hm : x ∈ Q) (ha : Uses a x P)
    (hc : List.Chain (fun u v => ¬ core u ∧ visits L R u = 2 ∧ Uses u v P) x (y :: t)) :
    List.IsInfix (a :: x :: y :: t) Q ∨ List.IsInfix (a :: x :: y :: t).reverse Q := by
  have hx := (List.chain_cons.mp hc).1
  have hax := (h.doubleton hx.1 hx.2.1 hp hq ha.symm hm).symm
  exact chain_infix hn hs hax.mem (.cons hax (h.propagate hp hq hm hc))

/-- Index both sides separately, so even equal lists are distinct copies. -/
def copy (L R : ι → List V) (i : ι × Bool) : List V := if i.2 then L i.1 else R i.1

omit [Fintype ι] in
private theorem copy_occurs (i : ι × Bool) : Occurs L R (copy L R i) := by
  refine ⟨i.1, ?_⟩
  unfold copy
  split <;> simp

/-- At a doubleton the other copy exists and is unique. -/
theorem doubleton_mate (htwo : visits L R x = 2) {i : ι × Bool} (hm : x ∈ copy L R i) :
    ∃! j, j ≠ i ∧ x ∈ copy L R j := by
  let S : Finset (ι × Bool) := univ.filter (fun j => x ∈ copy L R j)
  have hc : S.card = 2 := by
    rw [← htwo]
    unfold S visits tally
    rw [card_eq_sum_ones, sum_filter, Fintype.sum_prod_type]
    refine sum_congr rfl fun j _ => ?_
    rw [Fintype.sum_bool]
    by_cases hL : x ∈ L j <;> by_cases hR : x ∈ R j <;> simp [copy, hL, hR]
  have hi : i ∈ S := mem_filter.mpr ⟨mem_univ _, hm⟩
  have he : (S.erase i).card = 1 := by rw [card_erase_of_mem hi, hc]
  obtain ⟨j, hj⟩ := card_eq_one.mp he
  have heq (k : ι × Bool) : k ≠ i ∧ x ∈ copy L R k ↔ k = j := by
    simpa [S] using (show k ∈ S.erase i ↔ k = j by rw [hj, mem_singleton])
  exact ⟨j, (heq j).mpr rfl, fun k hk => (heq k).mp hk⟩

/-- Unique partner copy for a bracketed run. Uniqueness is by occurrence
index, not by list value. No choice of a global encoding is assumed. -/
theorem EdgeEven.run_mate (h : EdgeEven L R core) (hn : ∀ j, (copy L R j).Nodup)
    {i : ι × Bool} {a : V} {t : List V} (hs : (a :: x :: y :: t).Nodup)
    (ha : Uses a x (copy L R i))
    (hc : List.Chain (fun u v => ¬ core u ∧ visits L R u = 2 ∧ Uses u v (copy L R i))
      x (y :: t)) :
    ∃! j, j ≠ i ∧ x ∈ copy L R j ∧
      (List.IsInfix (a :: x :: y :: t) (copy L R j) ∨
       List.IsInfix (a :: x :: y :: t).reverse (copy L R j)) := by
  obtain ⟨j, ⟨hne, hj⟩, unique⟩ := doubleton_mate (List.chain_cons.mp hc).1.2.1 ha.symm.mem
  exact ⟨j, ⟨hne, hj, h.run_infix (copy_occurs i) (copy_occurs j) (hn j) hs hj ha hc⟩,
    fun k hk => unique k ⟨hk.1, hk.2.1⟩⟩

/-- Full defect bound for finite families of simple paired paths. The support
`S` is exactly the set of visited outside labels. Parity is an assumption;
there is no assumption on multiplicities, charges, or agreement at doubletons. -/
theorem paired_defect {S : Finset V} (heven : EdgeEven L R core)
    (hend : ∀ i, ToCore core (L i) ∧ ToCore core (R i))
    (hsimple : ∀ i, (L i).Nodup ∧ (R i).Nodup)
    (hstart : ∀ i, ∃ a l r, L i = a :: l ∧ R i = a :: r)
    (hdiff : ∀ i, L i ≠ R i)
    (hsupp : ∀ x, x ∈ S ↔ ¬ core x ∧ ∃ i, x ∈ L i ∨ x ∈ R i) :
    Fintype.card ι ≤ defect S (visits L R) ∧
    highSlots S (visits L R) ≤ 3 * defect S (visits L R) ∧
    ∑ x ∈ S, visits L R x = 2 * S.card + defect S (visits L R) := by
  have has_branch (i : ι) : ∃ x, ¬ core x ∧ Branch (L i) (R i) x := by
    obtain ⟨a, l, r, hl, hr⟩ := hstart i
    obtain ⟨hL, hR⟩ := hend i
    have hne := hdiff i
    rw [hl] at hL
    rw [hr] at hR
    rw [hl, hr] at hne ⊢
    exact first_branch hL hR hne
  let f (i : ι) := Classical.choose (has_branch i)
  have hf (i : ι) : ¬ core (f i) ∧ Branch (L i) (R i) (f i) :=
    Classical.choose_spec (has_branch i)
  have hv (i : ι) : f i ∈ L i ∧ f i ∈ R i := by
    obtain ⟨hl, hr, _⟩ := (hf i).2.separates (hsimple i).1 (hsimple i).2
    exact ⟨hl, hr⟩
  let charge (x : V) := #{i | f i = x}
  apply incidence_bounds (charge := charge)
  · intro x hx
    obtain ⟨ho, i, hi⟩ := (hsupp x).mp hx
    obtain ⟨y, hy⟩ : ∃ y, Uses x y (L i) ∨ Uses x y (R i) := by
      rcases hi with hl | hr
      · obtain ⟨y, hy⟩ := (hend i).1.has_edge ho hl
        exact ⟨y, Or.inl hy⟩
      · obtain ⟨y, hy⟩ := (hend i).2.has_edge ho hr
        exact ⟨y, Or.inr hy⟩
    exact (heven.two ho hy).trans (sum_le_sum fun j _ =>
      Nat.add_le_add (edge_le_visit x y (L j)) (edge_le_visit x y (R j)))
  · rw [← card_univ]
    exact (card_eq_sum_card_fiberwise (s := univ) (t := S) (f := f)
      (fun i _ => (hsupp _).mpr ⟨(hf i).1, i, Or.inl (hv i).1⟩)).symm
  · intro x _ hx
    obtain ⟨i, hi⟩ := card_pos.mp hx
    obtain ⟨_, rfl⟩ := mem_filter.mp hi
    exact heven.branch_high (hf i).1 (hf i).2 (hsimple i).1 (hsimple i).2
  · intro x _
    unfold charge
    rw [card_eq_sum_ones, sum_filter, mul_sum]
    refine sum_le_sum fun i _ => ?_
    by_cases h : f i = x
    · subst x
      simp [hv i]
    · simp [h]

/-! ## Cost arithmetic for fixed terminals

These inequalities bound explicit products of integer choice counts. They do
not assert that diagrams inject into codes of these sizes. `B` is a scale
large enough to absorb constants in the bounds for slots and moment order.
-/

theorem gram_exponent {H d p : ℕ} (hh : H ≤ 3 * d) (hp : p ≤ d) :
    2 * H + p + d ≤ 8 * d := by omega

theorem entry_exponent {H d : ℕ} (p : ℕ) (hh : H ≤ 3 * d) :
    p + 3 * H ≤ p + 9 * d := by omega

theorem residual_exponent {R p : ℕ} (d : ℕ) (hr : 3 * p ≤ R) :
    3 * R - 4 * p + 9 * d ≤ 5 * p + 3 * (R - 3 * p) + 9 * d := by omega

/-- Binomial position cost times the cost of assigning one of `K` symbols
per mark. Use the central binomial coefficient instead of Stirling. -/
theorem mark_cost (T K : ℕ) : T.choose K * K ^ K ≤ (4 * T) ^ K := by
  by_cases hk : K = 0
  · simp [hk]
  have hfact : K ^ K ≤ K.factorial * 4 ^ K := by
    calc
      _ ≤ (2 * K + 1 - K) ^ K := Nat.pow_le_pow_left (by omega) _
      _ ≤ (2 * K).descFactorial K := Nat.pow_sub_le_descFactorial _ _
      _ = K.factorial * (2 * K).choose K := Nat.descFactorial_eq_factorial_mul_choose _ _
      _ ≤ K.factorial * 2 ^ (2 * K) :=
        Nat.mul_le_mul_left _ (Nat.choose_le_two_pow _ _ (by omega)).le
      _ = _ := by rw [Nat.pow_mul]
  calc
    _ ≤ T.choose K * (K.factorial * 4 ^ K) := Nat.mul_le_mul_left _ hfact
    _ = 4 ^ K * T.descFactorial K := by
      rw [Nat.descFactorial_eq_factorial_mul_choose]
      ac_rfl
    _ ≤ 4 ^ K * T ^ K := Nat.mul_le_mul_left _ (Nat.descFactorial_le_pow _ _)
    _ = _ := (Nat.mul_pow _ _ _).symm

/-- The factor `H^p` uses only `p` powers of the moment scale: the cost of
replacing `H` by `p` is exponential in the defect, not in `p log p`. -/
theorem high_pow_cost {H d p : ℕ} (hh : H ≤ 3 * d) (hp : p ≤ d) :
    H ^ p ≤ 6 ^ d * p ^ p := by
  by_cases hzero : p = 0
  · simp only [hzero, pow_zero, mul_one]
    exact Nat.one_le_pow _ _ (by decide)
  have hb : d ≤ 2 ^ (d / p) * p := by
    rw [Nat.mul_comm]
    exact (Nat.lt_mul_div_succ d (by omega : 0 < p)).le.trans
      (Nat.mul_le_mul_left p Nat.lt_two_pow_self)
  calc
    _ ≤ (3 * (2 ^ (d / p) * p)) ^ p :=
      Nat.pow_le_pow_left (hh.trans (Nat.mul_le_mul_left 3 hb)) _
    _ = (3 ^ p * 2 ^ (d / p * p)) * p ^ p := by
      rw [Nat.mul_pow, Nat.mul_pow, Nat.pow_mul, Nat.mul_assoc]
    _ ≤ (3 ^ d * 2 ^ d) * p ^ p := Nat.mul_le_mul_right _ (Nat.mul_le_mul
      (Nat.pow_le_pow_right (by decide) hp)
      (Nat.pow_le_pow_right (by decide) (Nat.div_mul_le_self _ _)))
    _ = _ := by rw [← Nat.mul_pow]

/-- `T` slots, `H` high positions with `h` distinct labels, and `q` run pairs.
The exponent `H-h` pays for noninitial high-label occurrences. -/
theorem gram_cost {T H h d p q B A : ℕ}
    (hid : H = 2 * h + d) (hh : H ≤ 3 * d) (hpos : 0 < p) (hp : p ≤ d)
    (hq : 2 * q ≤ 2 * p + H) (ha : 0 < A)
    (ht : 8 * T ≤ B ^ 2) (hs : H ≤ B ^ 2) (hb : p ≤ B) :
    T.choose H * 2 ^ H * H ^ (H - h) * (A * H) ^ q ≤
      (A ^ 3 * 6) ^ d * B ^ (8 * d) := by
  have h1 : T.choose H * H ^ H * 2 ^ H ≤ B ^ (2 * H) := by
    calc
      _ ≤ (4 * T) ^ H * 2 ^ H := Nat.mul_le_mul_right _ (mark_cost T H)
      _ = (8 * T) ^ H := by
        rw [← Nat.mul_pow, show 4 * T * 2 = 8 * T by omega]
      _ ≤ B ^ (2 * H) := by rw [Nat.pow_mul]; exact Nat.pow_le_pow_left ht _
  have h2 : H ^ (H - h) * H ^ q ≤ H ^ H * H ^ p * H ^ (d / 2) := by
    simp only [← Nat.pow_add]
    exact Nat.pow_le_pow_right (by omega) (by omega)
  have h3 : H ^ (d / 2) ≤ B ^ d := by
    calc
      _ ≤ (B ^ 2) ^ (d / 2) := Nat.pow_le_pow_left hs _
      _ ≤ B ^ d := by
        rw [← Nat.pow_mul]
        exact Nat.pow_le_pow_right (by omega) (by omega)
  calc
    _ = T.choose H * 2 ^ H * A ^ q * (H ^ (H - h) * H ^ q) := by
      rw [Nat.mul_pow, Nat.mul_assoc _ (H ^ (H - h)),
        Nat.mul_left_comm (H ^ (H - h)) (A ^ q), Nat.mul_assoc (T.choose H * 2 ^ H)]
    _ ≤ T.choose H * 2 ^ H * A ^ q * (H ^ H * H ^ p * H ^ (d / 2)) :=
      Nat.mul_le_mul_left _ h2
    _ = A ^ q * (T.choose H * H ^ H * 2 ^ H) * H ^ p * H ^ (d / 2) := by ac_rfl
    _ ≤ A ^ (3 * d) * B ^ (2 * H) * (6 ^ d * B ^ p) * B ^ d :=
      Nat.mul_le_mul (Nat.mul_le_mul (Nat.mul_le_mul
        (Nat.pow_le_pow_right ha (by omega)) h1)
        ((high_pow_cost hh hp).trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hb _)))) h3
    _ = (A ^ 3 * 6) ^ d * B ^ (2 * H + p + d) := by
      rw [Nat.mul_pow, ← Nat.pow_mul, Nat.pow_add, Nat.pow_add]
      ac_rfl
    _ ≤ _ := Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by omega) (gram_exponent hh hp))

/-- For `K` marks in `T` slots with a palette of `L` symbols and `q` run
pairs with at most `G` choices each. -/
theorem code_cost {T K L q G C B : ℕ} (hl : L ≤ C * K)
    (ht : 4 * C * T ≤ B ^ 2) (hg : G ≤ B ^ 2) :
    T.choose K * L ^ K * G ^ q ≤ B ^ (2 * K + 2 * q) := by
  have hm : T.choose K * L ^ K ≤ B ^ (2 * K) := by
    calc
      _ ≤ T.choose K * (C * K) ^ K := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hl _)
      _ = C ^ K * (T.choose K * K ^ K) := by rw [Nat.mul_pow, Nat.mul_left_comm]
      _ ≤ C ^ K * (4 * T) ^ K := Nat.mul_le_mul_left _ (mark_cost _ _)
      _ = (4 * C * T) ^ K := by rw [← Nat.mul_pow, Nat.mul_left_comm, Nat.mul_assoc]
      _ ≤ B ^ (2 * K) := by rw [Nat.pow_mul]; exact Nat.pow_le_pow_left ht _
  rw [Nat.pow_add, Nat.pow_mul B 2 q]
  exact Nat.mul_le_mul hm (Nat.pow_le_pow_left hg _)

/-- A coordinate with fixed initial and terminal labels. -/
theorem entry_cost {T H d p L q G C B : ℕ} (hh : H ≤ 3 * d) (hq : 2 * q ≤ p + H)
    (hl : L ≤ C * H) (ht : 4 * C * T ≤ B ^ 2) (hg : G ≤ B ^ 2) (hb : 0 < B) :
    T.choose H * L ^ H * G ^ q ≤ B ^ (p + 9 * d) := by
  apply (code_cost hl ht hg).trans
  exact Nat.pow_le_pow_right hb (le_trans (by omega) (entry_exponent p hh))

/-- For cycles rooted at one of `E` edited edges. Its endpoints consume two
of the core slots per cycle, leaving `K` marks in addition to those roots. -/
theorem residual_cost {T H d p R K E L q G C B : ℕ} (hh : H ≤ 3 * d) (hr : 3 * p ≤ R)
    (hk : K = R - 2 * p + H) (hq : 2 * q ≤ K + p)
    (hl : L ≤ C * K) (ht : 4 * C * T ≤ B ^ 2) (hg : G ≤ B ^ 2)
    (he : E ≤ B) (hb : 0 < B) :
    E ^ p * (T.choose K * L ^ K * G ^ q) ≤ B ^ (5 * p + 3 * (R - 3 * p) + 9 * d) := by
  calc
    _ ≤ B ^ p * B ^ (2 * K + 2 * q) :=
      Nat.mul_le_mul (Nat.pow_le_pow_left he _) (code_cost hl ht hg)
    _ ≤ _ := by
      rw [← Nat.pow_add]
      exact Nat.pow_le_pow_right hb (le_trans (by omega) (residual_exponent d hr))

end NCV.DiagramVII
