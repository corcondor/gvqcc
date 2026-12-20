import NCV.TraceX
import Mathlib.Algebra.Lie.Engel

/-!
# Trace-zero algebras and common flags

`J` is a linear subspace of endomorphisms closed under composition; it need
not contain the identity. The stable-image method of `NCV.TraceX` gives
nilpotence element by element, and Engel's theorem makes it simultaneous.
The field can be any field of characteristic zero.
-/

namespace NCV.FlagXI

open LinearMap Module Submodule

variable {K V : Type*} [Field K] [AddCommGroup V] [Module K V]
  [FiniteDimensional K V] {J : Submodule K (End K V)}

/-- On a stabilized image `P = gV = g²V`, `g` acts bijectively. Left multiplication
by `g` thus acts injectively, hence surjectively, on `J ∩ g End(V)`. A preimage of
`g` there is a projection onto `P`, whose trace is its rank. -/
private theorem stable_eq_zero [CharZero K] (hm : J * J ≤ J)
    (ht : ∀ f ∈ J, trace K V f = 0) {g : End K V} (hg : g ∈ J)
    (hs : LinearMap.range (g * g) = LinearMap.range g) : g = 0 := by
  let P := LinearMap.range g
  have hgP : Set.InjOn g P := by
    apply (LinearMap.injOn_iff_surjOn (p := P) (f := g) (fun v _ => ⟨v, rfl⟩)).mpr
    intro x hx
    have hx' : x ∈ LinearMap.range (g * g) := hs.symm ▸ (show x ∈ LinearMap.range g from hx)
    obtain ⟨v, hv⟩ := hx'
    exact ⟨g v, ⟨v, rfl⟩, hv⟩
  let L := LinearMap.mulLeft K g
  let S := J ⊓ LinearMap.range L
  have him : ∀ x ∈ S, ∀ v, x v ∈ P := by
    rintro x ⟨-, y, rfl⟩ v
    exact ⟨y v, rfl⟩
  have hL : Set.SurjOn L S S := by
    apply (LinearMap.injOn_iff_surjOn (p := S) (f := L)
      (fun x hx => ⟨hm (mul_mem_mul hg hx.1), x, rfl⟩)).mp
    intro x hx y hy heq
    exact LinearMap.ext fun v => hgP (him x hx v) (him y hy v) (DFunLike.congr_fun heq v)
  obtain ⟨e, he, heq⟩ := hL (show g ∈ S from ⟨hg, 1, mul_one g⟩)
  have hr : e.restrict (p := P) (q := P) (fun v _ => him e he v) = 1 := by
    apply LinearMap.ext
    intro v
    exact Subtype.ext (hgP (him e he v) v.property (DFunLike.congr_fun heq v.val))
  have ht' := trace_restrict_eq_of_forall_mem P e (him e he)
  rw [hr, trace_one, ht e he.1, Nat.cast_eq_zero] at ht'
  exact range_eq_bot.mp (Submodule.finrank_eq_zero.mp ht')

/-- In a multiplicatively closed trace-zero subspace every element is nilpotent. -/
theorem isNilpotent_of_trace_zero [CharZero K] (hm : J * J ≤ J)
    (ht : ∀ f ∈ J, trace K V f = 0) {f : End K V} (hf : f ∈ J) : IsNilpotent f := by
  have hp : ∀ n : ℕ, f ^ (n + 1) ∈ J := by
    intro n
    induction n with
    | zero => simpa using hf
    | succ n ih => rw [pow_succ]; exact hm (mul_mem_mul ih hf)
  obtain ⟨n, hn⟩ := Filter.eventually_atTop.mp f.eventually_iInf_range_pow_eq
  refine ⟨n + 1, stable_eq_zero hm ht (hp n) ?_⟩
  rw [← pow_add]
  exact (hn _ (by omega)).symm.trans (hn _ (by omega))

/-- For a multiplicatively closed family (for instance, positive paths
extended by zero, with zero adjoined) it suffices to test individual traces.
All linear combinations in its span are then nilpotent. -/
theorem isNilpotent_of_mem_span [CharZero K] {S : Set (End K V)}
    (hm : ∀ f ∈ S, ∀ g ∈ S, f * g ∈ S) (ht : ∀ f ∈ S, trace K V f = 0)
    {f : End K V} (hf : f ∈ span K S) : IsNilpotent f := by
  have hmul : span K S * span K S ≤ span K S := by
    rw [Submodule.span_mul_span]
    exact span_mono (Set.mul_subset_iff.mpr hm)
  have htr : span K S ≤ ker (trace K V) := span_le.mpr fun g hg => mem_ker.mpr (ht g hg)
  exact isNilpotent_of_trace_zero hmul (fun _ hg => mem_ker.mp (htr hg)) hf

/-- The trace-power criterion needs only a tail of the powers. No splitting
field, eigenvalues, or Newton identities are required. -/
theorem isNilpotent_iff_trace_pow_eventually_zero [CharZero K] (f : End K V) :
    IsNilpotent f ↔ ∃ N : ℕ, ∀ n ≥ N, trace K V (f ^ n) = 0 := by
  constructor
  · rintro ⟨N, hN⟩
    refine ⟨N, ?_⟩
    intro n hn
    obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hn
    rw [pow_add, hN, zero_mul, map_zero]
  · rintro ⟨N, hN⟩
    let S := {g : End K V | ∃ n ≥ N, f ^ n = g}
    have hm : ∀ g ∈ S, ∀ h ∈ S, g * h ∈ S := by
      rintro _ ⟨i, hi, rfl⟩ _ ⟨j, -, rfl⟩
      exact ⟨i + j, by omega, pow_add f i j⟩
    have ht : ∀ g ∈ S, trace K V g = 0 := by
      rintro _ ⟨i, hi, rfl⟩
      exact hN i hi
    have hf : f ^ N ∈ span K S := subset_span ⟨N, le_rfl, rfl⟩
    obtain ⟨m, hm'⟩ := isNilpotent_of_mem_span hm ht hf
    exact ⟨N * m, by rw [pow_mul, hm']⟩

/-- Engel's theorem in the form needed here: no nonzero subspace is
contained in the span of its own images under `J`. -/
theorem eq_bot_of_le_smul (hm : J * J ≤ J) (hn : ∀ f ∈ J, IsNilpotent f)
    {W : Submodule K V} (hW : W ≤ J • W) : W = ⊥ := by
  let L : LieSubalgebra K (End K V) :=
    { J with
      lie_mem' := fun {_ _} hx hy => J.sub_mem (hm (mul_mem_mul hx hy)) (hm (mul_mem_mul hy hx)) }
  have hnil : LieModule.IsNilpotent L V :=
    (LieModule.isNilpotent_iff_forall' (R := K)).mpr fun x => hn x.val x.property
  obtain ⟨n, hn'⟩ := (LieModule.isNilpotent_iff K L V).mp hnil
  have hle : ∀ k, W ≤ (LieModule.lowerCentralSeries K L V k).toSubmodule := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      rw [LieModule.lowerCentralSeries_succ]
      apply hW.trans
      apply Submodule.smul_le.mpr
      intro f hf v hv
      exact LieSubmodule.lie_mem_lie (I := (⊤ : LieIdeal K L)) (x := ⟨f, hf⟩)
        (N := LieModule.lowerCentralSeries K L V k) (LieSubmodule.mem_top _) (ih hv)
  exact eq_bot_iff.mpr (by simpa only [hn', LieSubmodule.bot_toSubmodule] using hle n)

omit [FiniteDimensional K V] in
private theorem action_mul (I J : Submodule K (End K V)) (W : Submodule K V) :
    (I * J) • W = I • J • W := Submodule.smul_assoc I J W

section Trace

variable [CharZero K] (hm : J * J ≤ J) (ht : ∀ f ∈ J, trace K V f = 0)
include hm ht

/-- For any invariant subspace `W`, the filtration `J^n W` drops strictly
at each step until it reaches zero. Take `W = ⊤` for the ambient space. -/
theorem pow_smul_lt {W : Submodule K V} (hW : J • W ≤ W) (n : ℕ)
    (hne : J ^ n • W ≠ ⊥) : J ^ (n + 1) • W < J ^ n • W := by
  apply lt_of_le_not_le
  · rw [pow_succ J, action_mul (J ^ n) J W]
    exact Submodule.smul_mono le_rfl hW
  · rw [pow_succ' J, action_mul J (J ^ n) W]
    exact fun h => hne (eq_bot_of_le_smul hm (fun _ => isNilpotent_of_trace_zero hm ht) h)

/-- On an invariant subspace, the dimension is an upper bound on the
length of any nonvanishing filtration, counting the initial space. -/
theorem pow_smul_eq_bot {W : Submodule K V} (hW : J • W ≤ W) {n : ℕ}
    (hn : finrank K W ≤ n) : J ^ n • W = ⊥ := by
  have hd : ∀ k : ℕ, finrank K (J ^ k • W : Submodule K V) ≤ finrank K W - k := by
    intro k
    induction k with
    | zero => rw [pow_zero J, Submodule.one_smul, Nat.sub_zero]
    | succ k ih =>
      by_cases h : J ^ k • W = ⊥
      · rw [pow_succ' J, action_mul J (J ^ k) W, h, Submodule.smul_bot, finrank_bot]
        exact Nat.zero_le _
      · have := Submodule.finrank_lt_finrank_of_lt (pow_smul_lt hm ht hW k h)
        omega
  exact Submodule.finrank_eq_zero.mp (Nat.eq_zero_of_le_zero ((hd n).trans (Nat.sub_eq_zero_of_le hn).le))

/-- Simultaneous nilpotence: the whole subspace power vanishes, not only
individual powers of its members. This also covers dimension zero. -/
theorem pow_eq_bot {n : ℕ} (hn : finrank K V ≤ n) : J ^ n = ⊥ := by
  have h := pow_smul_eq_bot hm ht (W := ⊤) le_top (n := n) (by rwa [finrank_top])
  apply (J ^ n).eq_bot_iff.mpr
  intro f hf
  apply LinearMap.ext
  intro v
  have hv : f v ∈ J ^ n • (⊤ : Submodule K V) := smul_mem_smul hf (mem_top : v ∈ ⊤)
  rw [h] at hv
  exact hv

/-- Ordered products of arbitrary members vanish at length `dim V`. -/
theorem prod_eq_zero (l : List (End K V)) (hl : ∀ f ∈ l, f ∈ J)
    (hlen : finrank K V ≤ l.length) : l.prod = 0 := by
  have hmem : l.prod ∈ J ^ l.length := by
    clear hlen
    induction l with
    | nil => rw [List.prod_nil, List.length_nil, pow_zero J]; exact Submodule.one_le.mp le_rfl
    | cons f l ih =>
      rw [List.prod_cons, List.length_cons, pow_succ' J]
      exact mul_mem_mul (hl f List.mem_cons_self) (ih (fun x hx => hl x (List.mem_cons_of_mem _ hx)))
  rw [pow_eq_bot hm ht hlen] at hmem
  exact hmem

end Trace

/-- A trace test for nilpotence of a nonunital associative algebra of operators. -/
theorem trace_zero_iff_pow_eq_bot [CharZero K] (hm : J * J ≤ J) :
    (∀ f ∈ J, trace K V f = 0) ↔ J ^ finrank K V = ⊥ := by
  refine ⟨fun ht => pow_eq_bot hm ht le_rfl, ?_⟩
  intro h f hf
  have hp := J.pow_mem_pow hf (finrank K V)
  rw [h] at hp
  exact (LinearMap.isNilpotent_trace_of_isNilpotent ⟨finrank K V, hp⟩).eq_zero

omit [FiniteDimensional K V] in
/-- Every proper subspace misses a vector which all operators send into it.
The subspace need not be invariant. -/
theorem exists_lowered_vector {d : ℕ} (hn : J ^ d = ⊥) {W : Submodule K V} (hw : W ≠ ⊤) :
    ∃ v ∉ W, ∀ f ∈ J, f v ∈ W := by
  by_contra! hc
  have h : ∀ k : ℕ, J ^ k • (⊤ : Submodule K V) ≤ W → (⊤ : Submodule K V) ≤ W := by
    intro k
    induction k with
    | zero => rw [pow_zero J, Submodule.one_smul]; exact id
    | succ k ih =>
      rw [pow_succ' J, action_mul J (J ^ k) (⊤ : Submodule K V)]
      intro hle
      apply ih
      intro v hv
      by_contra hv'
      obtain ⟨f, hf, hfv⟩ := hc v hv'
      exact hfv (hle (smul_mem_smul hf hv))
  exact hw (top_unique (h d (by rw [hn, Submodule.bot_smul]; exact bot_le)))

/-- A complete ascending flag common to the whole algebra. On each
successive quotient every operator acts as zero. -/
theorem exists_lowering_flag [CharZero K] (hm : J * J ≤ J) (ht : ∀ f ∈ J, trace K V f = 0) :
    ∃ F : ℕ → Submodule K V, F 0 = ⊥ ∧ F (finrank K V) = ⊤ ∧ Monotone F ∧
      (∀ i ≤ finrank K V, finrank K (F i) = i) ∧ ∀ i, J • F (i + 1) ≤ F i := by
  have hn := (trace_zero_iff_pow_eq_bot hm).mp ht
  have hv : ∀ W : Submodule K V, ∃ v : V, (W ≠ ⊤ → v ∉ W) ∧ ∀ f ∈ J, f v ∈ W := by
    intro W
    by_cases h : W = ⊤
    · exact ⟨0, fun h' => (h' h).elim, fun f _ => by rw [h]; exact mem_top⟩
    obtain ⟨v, h1, h2⟩ := exists_lowered_vector hn h
    exact ⟨v, fun _ => h1, h2⟩
  choose x hx hJ using hv
  let step := fun W : Submodule K V => W ⊔ K ∙ x W
  let F := fun n : ℕ => step^[n] ⊥
  have h0 : F 0 = ⊥ := rfl
  have hs : ∀ n, F (n + 1) = F n ⊔ K ∙ x (F n) := fun n => Function.iterate_succ_apply' step n ⊥
  have hmono : Monotone F := monotone_nat_of_le_succ fun n => by rw [hs]; exact le_sup_left
  have hr : ∀ i ≤ finrank K V, finrank K (F i) = i := by
    intro i hi
    induction i with
    | zero => rw [h0, finrank_bot]
    | succ i ih =>
      have hi' := ih (by omega)
      have hne : F i ≠ ⊤ := by
        intro he
        rw [he, finrank_top] at hi'
        omega
      have hx' := hx (F i) hne
      have hdis := disjoint_span_singleton_of_not_mem hx'
      have hnz : x (F i) ≠ 0 := fun hz => hx' (hz.symm ▸ (F i).zero_mem)
      have hdim := (F i).finrank_sup_add_finrank_inf_eq (K ∙ x (F i))
      rw [hdis.eq_bot, finrank_bot, add_zero, hi', finrank_span_singleton hnz] at hdim
      rw [hs, hdim]
  refine ⟨F, h0, eq_top_of_finrank_eq (hr _ le_rfl), hmono, hr, ?_⟩
  have step_le (i : ℕ) (hstable : J • F i ≤ F i) : J • F (i + 1) ≤ F i := by
    rw [hs, Submodule.smul_sup]
    refine sup_le hstable (Submodule.smul_le.mpr ?_)
    intro f hf v hv
    obtain ⟨c, rfl⟩ := mem_span_singleton.mp hv
    rw [Module.End.smul_def, map_smul]
    exact (F i).smul_mem c (hJ _ f hf)
  intro i
  induction i with
  | zero => apply step_le; rw [h0, Submodule.smul_bot]
  | succ i ih => exact step_le _ (ih.trans (hmono (Nat.le_succ _)))

/-- A single basis puts every operator in strictly upper triangular form.
In particular the trace criterion is also necessary. -/
theorem trace_zero_iff_strict_triangular [CharZero K] (hm : J * J ≤ J) :
    (∀ f ∈ J, trace K V f = 0) ↔
      ∃ b : Basis (Fin (finrank K V)) K V,
        ∀ f ∈ J, ∀ i j, j ≤ i → LinearMap.toMatrix b b f i j = 0 := by
  constructor
  · intro ht
    obtain ⟨F, h0, htop, hmono, hr, hl⟩ := exists_lowering_flag hm ht
    let d := finrank K V
    have hvec : ∀ i : Fin d, ∃ v ∈ F (i.val + 1), v ∉ F i.val := by
      intro i
      apply SetLike.exists_of_lt
      apply lt_of_le_of_ne (hmono (Nat.le_succ _))
      intro he
      have h := hr i.val i.isLt.le
      rw [he, hr _ i.isLt] at h
      omega
    choose v hv hne using hvec
    -- The first k vectors span F k, expressed by its universal property.
    have hspan (W : Submodule K V) (k : ℕ) (hk : k ≤ d)
        (hw : ∀ i : Fin d, i.val < k → v i ∈ W) : F k ≤ W := by
      induction k with
      | zero => rw [h0]; exact bot_le
      | succ k ih =>
        let i : Fin d := ⟨k, hk⟩
        have h1 : F k < F (k + 1) ⊓ W := by
          apply lt_of_le_not_le (le_inf (hmono (Nat.le_succ _))
            (ih (by omega) (fun j hj => hw j (by omega))))
          exact fun h => hne i (h ⟨hv i, hw i (Nat.lt_succ_self _)⟩)
        have h2 := Submodule.finrank_lt_finrank_of_lt h1
        rw [hr k (Nat.le_of_succ_le hk)] at h2
        have h3 : F (k + 1) ⊓ W = F (k + 1) := by
          apply Submodule.eq_of_le_of_finrank_le inf_le_left
          rw [hr _ hk]
          exact h2
        exact inf_eq_left.mp h3
    have htop' : ⊤ ≤ span K (Set.range v) := htop ▸
      hspan _ d le_rfl (fun i _ => subset_span (Set.mem_range_self i))
    let b := Basis.mk (linearIndependent_of_top_le_span_of_card_eq_finrank htop'
      (Fintype.card_fin d)) htop'
    have hb : ∀ i, b i = v i := fun i => Basis.mk_apply _ _ i
    refine ⟨b, ?_⟩
    intro f hf i j hji
    have hker : F j.val ≤ ker (b.coord i) := by
      apply hspan _ _ j.isLt.le
      intro k hk
      have hki : k ≠ i := ne_of_lt (lt_of_lt_of_le (show k < j from hk) hji)
      rw [← hb, mem_ker, Basis.coord_apply, Basis.repr_self, Finsupp.single_apply, if_neg hki]
    rw [LinearMap.toMatrix_apply, hb j]
    exact hker (hl j.val (smul_mem_smul hf (hv j)))
  · rintro ⟨b, hb⟩ f hf
    rw [trace_eq_matrix_trace K b]
    exact Finset.sum_eq_zero fun i _ => hb f hf i i le_rfl

/-- Mixed filtration for marked and neutral operators. If left composition
by `A` preserves `J`, the canonical filtration `F k = J^k V` is preserved
by `A` and strictly lowered by `J`. No closure of `A` itself is needed. -/
theorem exists_mixed_filtration [CharZero K] (hm : J * J ≤ J)
    (ht : ∀ f ∈ J, trace K V f = 0) {A : Submodule K (End K V)} (ha : A * J ≤ J) :
    ∃ F : ℕ → Submodule K V, F 0 = ⊤ ∧ F (finrank K V) = ⊥ ∧ Antitone F ∧
      (∀ k, A • F k ≤ F k) ∧ (∀ k, J • F k = F (k + 1)) ∧
      ∀ k, F k ≠ ⊥ → F (k + 1) < F k := by
  let F := fun k : ℕ => J ^ k • (⊤ : Submodule K V)
  have h0 : F 0 = ⊤ := by simp only [F, pow_zero J, Submodule.one_smul]
  have hs (k : ℕ) : J • F k = F (k + 1) := by
    simp only [F, pow_succ' J, action_mul]
  refine ⟨F, h0, ?_, ?_, ?_, hs, fun k => pow_smul_lt hm ht le_top k⟩
  · exact pow_smul_eq_bot hm ht le_top (by rw [finrank_top])
  · apply antitone_nat_of_succ_le
    intro k
    change J ^ (k + 1) • (⊤ : Submodule K V) ≤ J ^ k • (⊤ : Submodule K V)
    rw [pow_succ J, action_mul]
    exact Submodule.smul_mono le_rfl le_top
  · intro k
    cases k with
    | zero => rw [h0]; exact le_top
    | succ k =>
      rw [← hs, ← action_mul]
      exact Submodule.smul_mono ha le_rfl

omit [FiniteDimensional K V] in
/-- The jump argument, valid even in infinite dimension. A nil left ideal
annihilates every simple subquotient `H/L` of the action. Given `x ∈ H`,
the intermediate invariant subspace `L + Jx` must equal `L`: otherwise
some nilpotent operator fixes `x` modulo `L`. -/
theorem smul_le_of_simple_factor {A : Submodule K (End K V)} (hja : J ≤ A)
    (ha : A * J ≤ J) (hn : ∀ f ∈ J, IsNilpotent f) {L H : Submodule K V}
    (hlh : L ≤ H) (hl : A • L ≤ L) (hh : A • H ≤ H)
    (hs : ∀ W : Submodule K V, L ≤ W → W ≤ H → A • W ≤ W → W = L ∨ W = H) :
    J • H ≤ L := by
  apply Submodule.smul_le.mpr
  intro f hf x hx
  let U : Submodule K V := J.map (LinearMap.applyₗ x)
  have hu : U ≤ H := by
    rintro _ ⟨g, hg, rfl⟩
    exact hh (smul_mem_smul (hja hg) hx)
  have hstable : A • U ≤ U := by
    apply Submodule.smul_le.mpr
    rintro a ha' _ ⟨g, hg, rfl⟩
    exact ⟨a * g, ha (mul_mem_mul ha' hg), rfl⟩
  have hstep : A • (L ⊔ U) ≤ L ⊔ U := by
    rw [Submodule.smul_sup]
    exact sup_le_sup hl hstable
  rcases hs _ le_sup_left (sup_le hlh hu) hstep with he | he
  · exact (show U ≤ L from le_sup_right.trans he.le) ⟨f, hf, rfl⟩
  · have hx' : x ∈ L ⊔ U := he.symm ▸ hx
    obtain ⟨y, hy, _, ⟨g, hg, rfl⟩, heq⟩ := Submodule.mem_sup.mp hx'
    have hdiff : x - g x ∈ L := by
      change y + g x = x at heq
      rwa [← eq_sub_iff_add_eq.mpr heq]
    have hp : ∀ n : ℕ, x - (g ^ n) x ∈ L := by
      intro n
      induction n with
      | zero => simp
      | succ n ih =>
        have hsub : g (x - (g ^ n) x) ∈ L := hl (smul_mem_smul (hja hg) ih)
        rw [map_sub] at hsub
        rw [pow_succ', Module.End.mul_apply, ← sub_add_sub_cancel x (g x)]
        exact L.add_mem hdiff hsub
    obtain ⟨n, hgn⟩ := hn g hg
    have hxL : x ∈ L := by simpa [hgn] using hp n
    exact hl (smul_mem_smul (hja hf) hxL)

end NCV.FlagXI
