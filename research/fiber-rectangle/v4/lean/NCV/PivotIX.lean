import Mathlib.Algebra.Polynomial.Degree.Domain
import Mathlib.Logic.Equiv.Fin.Basic
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Fintype.BigOperators
import Mathlib.LinearAlgebra.LinearIndependent.Defs
import Mathlib.Tactic.Ring

/-! # Activation of the eight-factor gate

Each layer can use a fresh indeterminate, with the earlier layers in the
coefficient ring. The output is contracted before extracting the coefficient.
-/
noncomputable section
namespace NCV.PivotIX
open Finset Polynomial
variable {α R : Type*} [DecidableEq α] [CommRing R]

/-- Kronecker delta, with explicit target ring. -/
def δ (R : Type*) [CommRing R] (x y : α) : R := if x = y then 1 else 0

lemma swap_delta {σ : α → α} (hσ : Function.Involutive σ) (x y : α) :
    δ R (σ x) y = δ R x (σ y) := by
  have h : σ x = y ↔ x = σ y := ⟨fun e => by rw [← e, hσ x], fun e => by rw [e, hσ y]⟩
  simp only [δ, h]

/-- A switch between the constant tensor and a pin with equality wires. -/
def factor (R : Type*) [CommRing R] (p x y z : α) : R[X] :=
  1 + C (δ R x p * δ R y z) * X

/-- The orbit, in the order identity, two flips, double flip, then their
versions with exchanged inputs and the opposite output. -/
def gate (R : Type*) [CommRing R] (σ : α → α) (p x y z : α) : R[X] :=
  factor R p x y z * factor R p (σ x) y (σ z) *
  factor R p x (σ y) (σ z) * factor R p (σ x) (σ y) z *
  factor R p y x (σ z) * factor R p (σ y) x z *
  factor R p y (σ x) z * factor R p (σ y) (σ x) (σ z)

@[simp] theorem gate_constant (σ : α → α) (p x y z : α) : (gate R σ p x y z).coeff 0 = 1 := by
  simp [gate, factor]

theorem gate_linear {σ : α → α} (hσ : Function.Involutive σ) (p x y z : α) : (gate R σ p x y z).coeff 1 =
    δ R x p * δ R y z + δ R x (σ p) * δ R y (σ z) +
    δ R x p * δ R y z + δ R x (σ p) * δ R y (σ z) +
    δ R y p * δ R x (σ z) + δ R y (σ p) * δ R x z +
    δ R y p * δ R x (σ z) + δ R y (σ p) * δ R x z := by
  simp [gate, factor, mul_coeff_one, coeff_one, swap_delta hσ, hσ _]
  ring

lemma lift_delta (a b : α) : C (δ R a b) = δ R[X] a b := by
  simp [δ, apply_ite C]

lemma delta_pair {β : Type*} [DecidableEq β] (x y : α × β) :
    δ R x y = δ R x.1 y.1 * δ R x.2 y.2 := by
  obtain ⟨a,b⟩ := x
  obtain ⟨c,d⟩ := y
  by_cases ha : a = c <;> simp [δ, ha]

variable [Fintype α]

def output (σ : α → α) (p : α) (f g : α → R) (z : α) : R[X] :=
  ∑ x, ∑ y, C (f x * g y) * gate R σ p x y z

private lemma pick (f g : α → R) (p z : α) :
    (∑ x, ∑ y, f x * g y * (δ R x p * δ R y z)) = f p * g z := by
  simp [δ, mul_ite, ite_mul]

private lemma pick' (f g : α → R) (p z : α) :
    (∑ x, ∑ y, f x * g y * (δ R y p * δ R x z)) = f z * g p := by
  simp_rw [mul_comm (δ R _ p) (δ R _ z)]
  exact pick f g z p

theorem output_linear {σ : α → α} (hσ : Function.Involutive σ) (p : α) (f g : α → R) (z : α) :
    (output σ p f g z).coeff 1 =
      2 * (f p * g z + f (σ p) * g (σ z) + f (σ z) * g p + f z * g (σ p)) := by
  simp only [output, finset_sum_coeff, coeff_C_mul, gate_linear hσ, mul_add,
    sum_add_distrib, pick, pick']
  ring

/-- No input symmetry is needed: the contrast uses the two raw differences. -/
theorem contrast {σ : α → α} (hσ : Function.Involutive σ) (p : α) (f g : α → R) (z : α) :
    (output σ p f g z - output σ p f g (σ z)).coeff 1 =
      2 * ((f p - f (σ p)) * (g z - g (σ z)) - (g p - g (σ p)) * (f z - f (σ z))) := by
  simp only [coeff_sub, output_linear hσ, hσ _]
  ring

theorem contrast_constant (σ : α → α) (p : α) (f g : α → R) (z : α) :
    (output σ p f g z - output σ p f g (σ z)).coeff 0 = 0 := by
  simp [output, finset_sum_coeff]

/-- For skew inputs each of the four orientations gives the same contribution. -/
theorem pivot {σ : α → α} (hσ : Function.Involutive σ) (p : α) (f g : α → R)
    (hf : ∀ x, f (σ x) = -f x) (hg : ∀ x, g (σ x) = -g x) (z : α) :
    (output σ p f g z).coeff 1 = 4 * (f p * g z - g p * f z) := by
  rw [output_linear hσ, hf, hg, hf, hg]
  ring

section Independent
variable {ι : Type*} [Fintype ι]

private lemma leading_mul (f g : R[X]) (n : ℕ)
    (hf : ∀ m < n, f.coeff m = 0) (hg : g.coeff 0 = 0) :
    (f * g).coeff (n + 1) = f.coeff n * g.coeff 1 := by
  rw [coeff_mul, sum_eq_single_of_mem (n, 1) (by simp)]
  · intro ⟨a,b⟩ hab hne
    simp only [mem_antidiagonal] at hab
    change f.coeff a * g.coeff b = 0
    by_cases ha : a < n
    · rw [hf a ha, zero_mul]
    · have hb : b = 0 := by
        simp only [ne_eq, Prod.mk.injEq] at hne
        omega
      rw [hb, hg, mul_zero]

omit [DecidableEq α] [Fintype α] in
/-- Independent linear coefficients of vectors with zero constant term
imply independence of the full vectors, even over the larger ring `R[X]`. -/
theorem lift_independent (v : ι → α → R[X]) (h₀ : ∀ i z, (v i z).coeff 0 = 0)
    (h₁ : LinearIndependent R (fun i z => (v i z).coeff 1)) :
    LinearIndependent R[X] v := by
  apply Fintype.linearIndependent_iff.mpr
  intro c hc
  have vanish (n : ℕ) : ∀ i, (c i).coeff n = 0 := by
    induction n using Nat.strong_induction_on with
    | h n ih =>
      apply Fintype.linearIndependent_iff.mp h₁ (fun i => (c i).coeff n)
      funext z
      have e := congrArg (fun q : R[X] => q.coeff (n + 1)) (congrFun hc z)
      simp only [sum_apply, Pi.smul_apply, smul_eq_mul, Pi.zero_apply, finset_sum_coeff,
        coeff_zero] at e ⊢
      refine Eq.trans (sum_congr rfl fun i _ => ?_) e
      exact (leading_mul _ _ n (fun m hm => ih m hm i) (h₀ i z)).symm
  intro i
  exact Polynomial.ext fun n => by rw [vanish, coeff_zero]

omit [DecidableEq α] [Fintype α] in
/-- Eliminate one column of an independent family at any nonzero pivot. -/
theorem minors_independent [IsDomain R] [CharZero R] (v : Option ι → α → R)
    (hv : LinearIndependent R v) (p : α) (hp : v none p ≠ 0) :
    LinearIndependent R (fun (i : ι) z =>
      2 * (v none p * v (some i) z - v (some i) p * v none z)) := by
  apply Fintype.linearIndependent_iff.mpr
  intro c hc i
  let d : Option ι → R
    | none => -∑ j, c j * v (some j) p
    | some j => c j * v none p
  have hd : ∑ j, d j • v j = 0 := by
    funext z
    have e := congrFun hc z
    simp only [sum_apply, Pi.smul_apply, smul_eq_mul, Pi.zero_apply] at e
    suffices h : (2 : R) * (∑ j, d j • v j) z = 0 by
      exact (mul_eq_zero.mp h).resolve_left (OfNat.ofNat_ne_zero 2)
    rw [← e, Fintype.sum_option]
    simp only [Pi.add_apply, sum_apply, Pi.smul_apply, smul_eq_mul, d, neg_mul,
      sum_mul, ← sum_neg_distrib, ← sum_add_distrib, mul_sum]
    apply sum_congr rfl
    intro j _
    ring
  exact (mul_eq_zero.mp (Fintype.linearIndependent_iff.mp hv d hd (some i))).resolve_right hp

/-- With one fresh indeterminate per layer, the actual polynomial output
contrasts remain independent after consuming the pivot. -/
theorem independent_layer [IsDomain R] [CharZero R] {σ : α → α}
    (hσ : Function.Involutive σ) (f : Option ι → α → R)
    (hf : LinearIndependent R (fun i z => f i z - f i (σ z)))
    (p : α) (hp : f none p - f none (σ p) ≠ 0) :
    LinearIndependent R[X] (fun (i : ι) z =>
      output σ p (f none) (f (some i)) z - output σ p (f none) (f (some i)) (σ z)) := by
  apply lift_independent _ (fun i z => contrast_constant _ _ _ _ _)
  simp only [contrast hσ]
  exact minors_independent _ hf p hp

/-- The distinguished input `none` has a nonzero contrast somewhere;
selecting such a coordinate suffices simultaneously for all other inputs. -/
theorem exists_independent_layer [IsDomain R] [CharZero R] {σ : α → α}
    (hσ : Function.Involutive σ) (f : Option ι → α → R)
    (hf : LinearIndependent R (fun i z => f i z - f i (σ z))) :
    ∃ p : α, LinearIndependent R[X] (fun (i : ι) z =>
      output σ p (f none) (f (some i)) z - output σ p (f none) (f (some i)) (σ z)) := by
  obtain ⟨p,hp⟩ := Function.ne_iff.mp (hf.ne_zero none)
  exact ⟨p, independent_layer hσ f hf p hp⟩

/-- Existence of a sequence of shared selector pins that keeps the final
message asymmetric. At each step the coefficient ring gains one variable;
all other inputs are paired with the first, with the same pin and variable. -/
def Survives (σ : α → α) : (n : ℕ) → {S : Type*} → [CommRing S] →
    (Fin (n + 1) → α → S) → Prop
  | 0, _, _, f => ∃ z, f 0 z ≠ f 0 (σ z)
  | n + 1, _, _, f => ∃ p, Survives σ n (fun i => output σ p (f 0) (f i.succ))

/-- Independence at the input suffices for nonvanishing after every layer,
not just for a nonzero first variation at a single gate. -/
theorem survives_of_independent [IsDomain R] [CharZero R] {σ : α → α}
    (hσ : Function.Involutive σ) (n : ℕ) (f : Fin (n + 1) → α → R)
    (hf : LinearIndependent R (fun i z => f i z - f i (σ z))) : Survives σ n f := by
  induction n generalizing R with
  | zero =>
    obtain ⟨z,hz⟩ := Function.ne_iff.mp (hf.ne_zero 0)
    rw [Survives]
    exact ⟨z, sub_ne_zero.mp hz⟩
  | succ n ih =>
    obtain ⟨p,hp⟩ := exists_independent_layer hσ (f ∘ (finSuccEquiv (n + 1)).symm)
      (hf.comp _ (finSuccEquiv (n + 1)).symm.injective)
    simp only [Function.comp_apply, finSuccEquiv_symm_none, finSuccEquiv_symm_some] at hp
    rw [Survives]
    exact ⟨p, ih _ hp⟩

end Independent

/-- A trivalent center, its first edge incident to the selector. -/
def star (W L M : α → α → R) (s a b : α) : R := ∑ k, W s k * L a k * M b k

private lemma delta_sum (a : α) (f : α → R) : (∑ k, δ R k a * f k) = f a := by
  simp [δ, ite_mul]

/-- A simultaneous rank-`r` encoding of the all-ones and identity matrices.
Use the constant vector and the differences `eₖ - eₒ` on the left; use
`1/r` and `eₖ - 1/r` on the right. No square roots are needed. -/
theorem equality_star (o : α) (u : R) (hu : (Fintype.card α : R) * u = 1) :
    ∃ W L M : α → α → R, ∀ s a b,
      star W L M s a b = if s = o then 1 else δ R a b := by
  let L (a k : α) := if k = o then (1 : R) else δ R k a - δ R o a
  let M (b k : α) := if k = o then (1 : R) else δ R k b - u
  let w (k : α) := if k = o then u else 1
  refine ⟨fun s k => if s = o then δ R k o else w k, L, M, ?_⟩
  intro s a b
  by_cases hs : s = o
  · simp only [star, hs, if_true, mul_assoc, delta_sum]
    simp [L, M]
  simp only [star, if_neg hs]
  have point (k : α) : w k * L a k * M b k =
      δ R k o * u + (δ R k a - δ R o a) * (δ R k b - u) := by
    by_cases hk : k = o <;> simp [L, M, w, hk, δ]
  have hsum : ∑ k, (δ R k b - u) = 0 := by
    simp [δ, sum_sub_distrib, nsmul_eq_mul, hu]
  simp only [point, sub_mul (δ R _ a), sum_add_distrib, sum_sub_distrib,
    ← mul_sum _ _ (δ R o a), hsum, delta_sum, mul_zero, sub_zero]
  ring

/-- A second center switches from all ones to a weighted point mass.
The selector activity `t` is absorbed into the first edge. -/
theorem pin_star (o i : α) (hi : i ≠ o) (p : α × α) (t : R) :
    ∃ W L M : α → α → R, ∀ s a b,
      star W L M s a b = δ R s o + δ R s i * (t * δ R (a,b) p) := by
  refine ⟨fun s k => δ R s o * δ R k o + δ R s i * t * δ R k i,
    fun a k => if k = o then 1 else δ R a p.1,
    fun b k => if k = o then 1 else δ R b p.2, ?_⟩
  intro s a b
  rw [delta_pair (a,b)]
  simp only [star, add_mul, sum_add_distrib, mul_assoc, ← mul_sum, delta_sum,
    if_true, if_neg hi, mul_one, one_mul]

/-- Three trivalent centers and a single common selector realize `factor`.
All four hidden spins take values in the original color type. -/
theorem realize_factor (o i : α) (hi : i ≠ o) (p : α × α)
    (u : R) (hu : (Fintype.card α : R) * u = 1) :
    ∃ W L M V P Q : α → α → R[X], ∀ x y z : α × α,
      (∑ s, star W L M s x.1 x.2 * star V P Q s y.1 z.1 * star V P Q s y.2 z.2) =
        factor R p x y z := by
  have hu' : (Fintype.card α : R[X]) * C u = 1 := by
    simpa using congrArg (C : R →+* R[X]) hu
  obtain ⟨W,L,M,hW⟩ := pin_star o i hi p (X : R[X])
  obtain ⟨V,P,Q,hV⟩ := equality_star o (C u) hu'
  refine ⟨W,L,M,V,P,Q,?_⟩
  intro x y z
  simp only [hW, Prod.mk.eta, add_mul, mul_assoc, sum_add_distrib, delta_sum,
    hV, if_neg hi, factor, delta_pair y z, map_mul, lift_delta, if_true]
  ring

/-- The third port is fixed by the involution on triple messages. -/
abbrev Triple (α : Type*) := (α × α) × α

def flip (x : Triple α) : Triple α := (x.1.swap, x.2)

omit [DecidableEq α] [Fintype α] in
theorem flip_involutive : Function.Involutive (flip (α := α)) := fun _ => rfl

/-- Bipartite factor. The middle selector `t` is on the same side as the four
centers. Each of its two equality links leads to a selector incident to two
stars. Its third edge, to the `u` port, carries the indeterminate. -/
def splitFactor (B W L M V P Q : α → α → R) (x y z : Triple α) : R :=
  ∑ t, B t x.2 *
    (∑ s, δ R s t * (star W L M s x.1.1 x.1.2 * star V P Q s y.1.1 z.1.1)) *
    (∑ s', δ R s' t * (star V P Q s' y.1.2 z.1.2 * star V P Q s' y.2 z.2))

/-- All seven hidden spins in a split factor use the same color type. The
three equality tests `(c,e)`, `(d,f)`, `(v,w)` reuse the same three matrices. -/
theorem realize_split (o i : α) (hi : i ≠ o) (p : Triple α)
    (u : R) (hu : (Fintype.card α : R) * u = 1) :
    ∃ B W L M V P Q : α → α → R[X], ∀ x y z : Triple α,
      splitFactor B W L M V P Q x y z = factor R p x y z := by
  have hu' : (Fintype.card α : R[X]) * C u = 1 := by
    simpa using congrArg (C : R →+* R[X]) hu
  obtain ⟨W,L,M,hW⟩ := pin_star o i hi p.1 (1 : R[X])
  obtain ⟨V,P,Q,hV⟩ := equality_star o (C u) hu'
  let B (t a : α) := δ R[X] t o + δ R[X] t i * (X * δ R[X] a p.2)
  refine ⟨B,W,L,M,V,P,Q,?_⟩
  intro x y z
  simp only [splitFactor, B, delta_sum, add_mul, mul_assoc, sum_add_distrib]
  have hio : δ R[X] i o = 0 := by simp [δ, hi]
  have hoi : δ R[X] o i = 0 := by simp [δ, hi.symm]
  have self (a : α) : δ R[X] a a = 1 := by simp [δ]
  simp only [hW, hV, self, hio, hoi, Prod.mk.eta, if_true, if_neg hi,
    factor, delta_pair x p, delta_pair y z, delta_pair y.1 z.1, map_mul, lift_delta]
  ring

end NCV.PivotIX
