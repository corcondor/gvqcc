import NCV.OrbitVII
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.Pigeonhole

/-!
# Parity gates on a connected network

The node bits select one of two local weights. Wire and terminal configurations
are summed *before* imposing parity invariance; the individual summands need
not have this symmetry. All sums use counting measure.
-/
noncomputable section
namespace NCV.GateVIII
open Finset NCV.Dimension NCV.OrbitVII

variable {ι : Type*} [DecidableEq ι] [Fintype ι]

/-- Exactly one node is odd. -/
def single (i : ι) : ι → Bool := fun j => decide (i = j)

lemma character_single (i : ι) : character univ (single i) = -1 := by
  simp [character, single, prod_ite_eq]

omit [Fintype ι] in
/-- A defect can move across any edge. Along a walk this transports a
single flip between its endpoints, without changing any other bits. -/
lemma move_flip {G : SimpleGraph ι} (f : (ι → Bool) → ℝ)
    (hedge : ∀ i j, G.Adj i j → ∀ b, f (shift b (single i)) = f (shift b (single j)))
    {i j : ι} (h : G.Reachable i j) (b : ι → Bool) :
    f (shift b (single i)) = f (shift b (single j)) := by
  obtain ⟨p⟩ := h
  induction p with
  | nil => rfl
  | cons ha _ ih => exact (hedge _ _ ha b).trans ih

/-- Local edge symmetries suffice: once all flips have been transported
to a fixed node, only their parity survives. -/
theorem parity_of_edge_moves {G : SimpleGraph ι} (hc : G.Preconnected) (k : ι)
    (f : (ι → Bool) → ℝ)
    (hedge : ∀ i j, G.Adj i j → ∀ b, f (shift b (single i)) = f (shift b (single j))) :
    ∀ b c, character univ b = character univ c → f b = f c := by
  let mask (s : Finset ι) := fun i => decide (i ∈ s)
  have reduce (s : Finset ι) (x : ι → Bool) : f (shift x (mask s)) =
      if character univ (mask s) = 1 then f x else f (shift x (single k)) := by
    induction s using Finset.induction_on generalizing x with
    | empty =>
      have h : shift x (mask ∅) = x := by funext i; simp [mask, shift]
      rw [h]; simp [mask, character]
    | @insert i s hi ih =>
      have ins : mask (insert i s) = shift (single i) (mask s) := by
        funext j
        by_cases h : i = j
        · subst j; simp [mask, shift, single, hi]
        · simp [mask, shift, single, Ne.symm h, h]
      have assoc (a b c : ι → Bool) : shift a (shift b c) = shift (shift a b) c := by
        funext j; simp [shift, Bool.xor_assoc]
      have cancel : shift (shift x (single k)) (single k) = x := by
        funext j; simp [shift]
      have commute : shift (shift x (single i)) (single k) = shift (shift x (single k)) (single i) := by
        rw [← assoc, ← assoc]
        apply congrArg (shift x); funext j; exact Bool.xor_comm _ _
      rw [ins, assoc, ih, commute, move_flip f hedge (hc i k) (shift x (single k)),
        cancel, move_flip f hedge (hc i k) x, character_shift, character_single]
      rcases mul_self_eq_one_iff.mp (character_mul_self univ (mask s)) with h | h <;>
        norm_num [h]
  have form (b : ι → Bool) : f b = if character univ b = 1 then
      f (fun _ => false) else f (single k) := by
    have hm : mask (univ.filter (fun i => b i)) = b := by funext i; simp [mask]
    have hz (x : ι → Bool) : shift (fun _ => false) x = x := by funext i; simp [shift]
    simpa only [hm, hz] using reduce (univ.filter (fun i => b i)) (fun _ => false)
  intro b c h
  rw [form b, form c, h]

/-- Each parity class contributes half the cube. The index `k` witnesses
nonemptiness and may be chosen arbitrarily. -/
theorem signed_sum_parity (f : (ι → Bool) → ℝ) (k : ι)
    (hf : ∀ b c, character univ b = character univ c → f b = f c) :
    (∑ b, character univ b * f b) =
      2 ^ (Fintype.card ι - 1) * (f (fun _ => false) - f (single k)) := by
  let u := f (fun _ => false)
  let v := f (single k)
  have h (b : ι → Bool) : character univ b * f b =
      (u - v) / 2 + character univ b * ((u + v) / 2) := by
    rcases mul_self_eq_one_iff.mp (character_mul_self univ b) with hb | hb
    · have hu : f b = u := hf _ _ (hb.trans (by simp [character]))
      rw [hu, hb]
      ring
    · have hv : f b = v := hf _ _ (hb.trans (character_single k).symm)
      rw [hv, hb]
      ring
  have hn : 0 < Fintype.card ι := Fintype.card_pos_iff.mpr ⟨k⟩
  simp only [h, sum_add_distrib, ← sum_mul, sum_character ⟨k, mem_univ k⟩,
    zero_mul, add_zero, sum_const, card_univ, nsmul_eq_mul, Fintype.card_fun,
    Fintype.card_bool, Nat.cast_pow, Nat.cast_ofNat]
  rw [show (2 : ℝ) ^ Fintype.card ι = 2 ^ (Fintype.card ι - 1) * 2 by
    rw [← pow_succ, Nat.sub_add_cancel hn]]
  dsimp [u, v]
  ring

/-- With all non-bit data fixed, the signed cube sum separates over gates. -/
theorem signed_sum_product (F : ι → Bool → ℝ) :
    (∑ b : ι → Bool, character univ b * ∏ i, F i (b i)) =
      ∏ i, (F i false - F i true) := by
  rw [show (∏ i, (F i false - F i true)) =
      ∏ i, ∑ t : Bool, (if t then (-1 : ℝ) else 1) * F i t by
    refine prod_congr rfl fun i _ => ?_
    simp [Fintype.sum_bool, sub_eq_add_neg, add_comm]]
  rw [Fintype.prod_sum (κ := fun _ => Bool)]
  simp only [character, prod_mul_distrib]

variable {Ω : Type*} [Fintype Ω]

/-- Unrestricted joint assignment `ω` (e.g. all terminal and wire colors),
with bit-independent weight `w` and conditional local gate weights `F`. -/
def partition (w : Ω → ℝ) (F : Ω → ι → Bool → ℝ) (b : ι → Bool) : ℝ :=
  ∑ ω, w ω * ∏ i, F ω i (b i)

/-- The parity gap equals the sum of local differences multiplied within
assignments, divided by the number of bit strings of either parity. -/
theorem partition_gap (w : Ω → ℝ) (F : Ω → ι → Bool → ℝ) (k : ι)
    (hf : ∀ b c, character univ b = character univ c → partition w F b = partition w F c) :
    partition w F (fun _ => false) - partition w F (single k) =
      (∑ ω, w ω * ∏ i, (F ω i false - F ω i true)) / 2 ^ (Fintype.card ι - 1) := by
  rw [eq_div_iff (pow_ne_zero _ (by norm_num : (2 : ℝ) ≠ 0)), mul_comm,
    ← signed_sum_parity _ k hf]
  simp only [partition, mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun ω _ => ?_
  simp only [mul_left_comm (character univ _) (w ω), ← mul_sum, signed_sum_product]

/-- Swapping the two colors on a wire is a permutation of joint assignments.
It toggles precisely the two endpoint factors and preserves the outside weight. -/
theorem partition_gap_of_swaps {G : SimpleGraph ι} (hc : G.Preconnected) (k : ι)
    (w : Ω → ℝ) (F : Ω → ι → Bool → ℝ)
    (hswap : ∀ i j, G.Adj i j → ∃ τ : Equiv.Perm Ω,
      (∀ ω, w (τ ω) = w ω) ∧
      ∀ ω l b, F (τ ω) l b = F ω l (b ^^ single i l ^^ single j l)) :
    partition w F (fun _ => false) - partition w F (single k) =
      (∑ ω, w ω * ∏ i, (F ω i false - F ω i true)) / 2 ^ (Fintype.card ι - 1) := by
  apply partition_gap w F k
  apply parity_of_edge_moves hc k
  intro i j hij b
  obtain ⟨τ, hw, hF⟩ := hswap i j hij
  unfold partition
  rw [← τ.bijective.sum_comp (fun ω => w ω * ∏ l, F ω l (shift b (single i) l))]
  simp [hw, hF, shift]

variable {P α : Type*} [DecidableEq P] [Fintype P]

/-- A gate multiplies center contributions `K` over all choices of one color
per port of the designated parity. Three ports give four factors per gate. -/
def gate (K : (P → α) → ℝ) (z : P → Bool → α) (s : Bool) : ℝ :=
  ∏ b : P → Bool, if character univ b = (if s then -1 else 1) then
    K (fun p => z p (b p)) else 1

/-- Reversing one port exchanges the even and odd gates. -/
theorem gate_swap (K : (P → α) → ℝ) (z : P → Bool → α) (p : P) (s : Bool) :
    gate K (fun q t => z q (t ^^ single p q)) s = gate K z (!s) := by
  have hi : Function.Involutive (fun b => shift b (single p)) := by
    intro b; funext q; simp [shift]
  unfold gate
  rw [← hi.bijective.prod_comp (fun b => if character univ b = (if !s then -1 else 1)
    then K (fun q => z q (b q)) else 1)]
  refine prod_congr rfl fun b _ => ?_
  rw [character_shift, character_single]
  cases s <;> simp [shift, neg_eq_iff_eq_neg]

/-- Equal colors at even one port kill the local difference. -/
theorem gate_eq_of_equal_port (K : (P → α) → ℝ) (z : P → Bool → α) (p : P)
    (he : z p false = z p true) : gate K z false = gate K z true := by
  have h : (fun q t => z q (t ^^ single p q)) = z := by
    funext q t
    by_cases hp : p = q
    · subst q; cases t <;> simp [single, he]
    · simp [single, hp]
  simpa only [h, Bool.not_false] using gate_swap K z p false

variable {V : Type*} [Fintype V] [DecidableEq V] [Fintype α]

/-- `V` indexes the vertices colored jointly outside the gate centers. Each
wire gives a permutation of these vertices reversing exactly one port at
both endpoints, with all other ports fixed. The decoration weight is invariant. -/
def WireSwaps (G : SimpleGraph ι) (z : ι → P → Bool → V) (w : (V → α) → ℝ) : Prop :=
  ∀ i j, G.Adj i j → ∃ τ : Equiv.Perm V, (∀ c, w (c ∘ τ) = w c) ∧
    ∀ l, if i = l ∨ j = l then
      ∃ p : P, ∀ q t, τ (z l q t) = z l q (t ^^ single p q)
    else ∀ q t, τ (z l q t) = z l q t

/-- Local weights induced by the incidence data `z` and a coloring `c`. -/
def gateWeights (z : ι → P → Bool → V) (K : ι → (P → α) → ℝ) (c : V → α) (i : ι) :
    Bool → ℝ := gate (K i) (fun p t => c (z i p t))

/-- The network formula with hypotheses directly on port incidences rather
than on the values of the partition function or the conditional weights. -/
theorem network_gap {G : SimpleGraph ι} (hc : G.Preconnected) (k : ι)
    {w : (V → α) → ℝ} {z : ι → P → Bool → V} (hw : WireSwaps G z w)
    (K : ι → (P → α) → ℝ) :
    partition w (gateWeights z K) (fun _ => false) - partition w (gateWeights z K) (single k) =
      (∑ c, w c * ∏ i, (gateWeights z K c i false - gateWeights z K c i true)) /
        2 ^ (Fintype.card ι - 1) := by
  apply partition_gap_of_swaps hc k
  intro i j hij
  obtain ⟨τ, hτ, hz⟩ := hw i j hij
  let e : Equiv.Perm (V → α) := Equiv.arrowCongr τ.symm (Equiv.refl α)
  refine ⟨e, hτ, ?_⟩
  intro c l b
  change gate (K l) (fun q t => c (τ (z l q t))) b =
    gate (K l) (fun q t => c (z l q t)) (b ^^ single i l ^^ single j l)
  specialize hz l
  split at hz
  next h =>
    obtain ⟨p, hp⟩ := hz
    have hb : (b ^^ single i l ^^ single j l) = !b := by
      rcases h with rfl | rfl <;> simp [single, hij.ne, hij.ne.symm]
    rw [hb]
    simpa only [hp] using gate_swap (K l) (fun q t => c (z l q t)) p b
  next h =>
    obtain ⟨hi, hj⟩ := not_or.mp h
    simp [hz, single, hi, hj]

/-- If each pair of terminals appears at a port (in either order), fewer
colors than terminals make the all-even and one-odd networks indistinguishable.
This holds for arbitrary center tensors and wire-invariant decorations. -/
theorem low_state_collision {G : SimpleGraph ι} (hc : G.Preconnected) (k : ι)
    {w : (V → α) → ℝ} {z : ι → P → Bool → V} (hw : WireSwaps G z w)
    (K : ι → (P → α) → ℝ) (T : Finset V)
    (cover : ∀ u ∈ T, ∀ v ∈ T, u ≠ v →
      ∃ i p t, z i p t = u ∧ z i p (!t) = v)
    (hcard : Fintype.card α < T.card) :
    partition w (gateWeights z K) (fun _ => false) = partition w (gateWeights z K) (single k) := by
  rw [← sub_eq_zero, network_gap hc k hw K]
  suffices (∑ c, w c * ∏ i, (gateWeights z K c i false - gateWeights z K c i true)) = 0 by
    rw [this, zero_div]
  refine sum_eq_zero fun c _ => ?_
  obtain ⟨u, v, huv, he⟩ := Fintype.exists_ne_map_eq_of_card_lt (fun u : T => c u)
    (by simpa using hcard)
  obtain ⟨i, p, t, hu, hv⟩ := cover u u.property v v.property (fun h => huv (Subtype.ext h))
  have h : c (z i p false) = c (z i p true) := by
    have ht : c (z i p t) = c (z i p (!t)) := by rw [hu, hv]; exact he
    cases t
    · exact ht
    · exact ht.symm
  apply mul_eq_zero_of_right
  apply prod_eq_zero (mem_univ i)
  exact sub_eq_zero.mpr (gate_eq_of_equal_port (K i) (fun q b => c (z i q b)) p h)

end NCV.GateVIII
