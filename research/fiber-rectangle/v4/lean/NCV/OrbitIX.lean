import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.SesquilinearForm
import Mathlib.Tactic.Ring

/-!
# The eight-factor orbit gate

A pin configuration is an index `i : ι` with reversal `σ`. Examples are
ordered pairs and triples with only the first two pins reversed. Each of
the three generators on the two inputs also reverses the output. The
contraction results need only these symmetries, so a kernel may already
include a sum over internal configurations.
-/

noncomputable section
namespace NCV.OrbitIX
open Finset

abbrev Kernel (ι : Type*) := ι → ι → ι → ℝ
abbrev Msg (ι : Type*) := ι → ℝ

variable {ι : Type*} (σ : ι → ι)

/-- Two independent reversals and exchange of the inputs, each coupled
with reversal of the output. -/
structure Equivariant (K : Kernel ι) : Prop where
  involutive : Function.Involutive σ
  left : ∀ i j k, K (σ i) j k = K i j (σ k)
  right : ∀ i j k, K i (σ j) k = K i j (σ k)
  exchange : ∀ i j k, K j i k = K i j (σ k)

/-- The eight group elements, retaining multiplicities even when some
colors coincide. No symmetry assumptions are made on `F`. -/
def orbit (F : Kernel ι) : Kernel ι := fun i j k =>
  F i j k * F (σ i) j (σ k) * F i (σ j) (σ k) * F (σ i) (σ j) k *
  F j i (σ k) * F (σ j) i k * F j (σ i) k * F (σ j) (σ i) (σ k)

theorem orbit_equivariant (hσ : Function.Involutive σ) (F : Kernel ι) :
    Equivariant σ (orbit σ F) := by
  refine ⟨hσ, ?_, ?_, ?_⟩ <;> intro i j k <;> simp only [orbit, hσ _] <;> ac_rfl

/-- Projection to the antisymmetric part of a message. -/
def anti : Msg ι →ₗ[ℝ] Msg ι where
  toFun x i := (x i - x (σ i)) / 2
  map_add' x y := by funext i; simp only [Pi.add_apply]; ring
  map_smul' r x := by funext i; simp only [RingHom.id_apply, Pi.smul_apply, smul_eq_mul]; ring

theorem anti_apply (x : Msg ι) (i : ι) : anti σ x i = (x i - x (σ i)) / 2 := rfl

theorem anti_eq (x : Msg ι) : anti σ x = (2 : ℝ)⁻¹ • (x - x ∘ σ) := by
  funext i
  simp only [anti_apply, Pi.smul_apply, smul_eq_mul, Pi.sub_apply, Function.comp_apply,
    div_eq_inv_mul]

theorem anti_swap (hσ : Function.Involutive σ) (x : Msg ι) (i : ι) :
    anti σ x (σ i) = -anti σ x i := by
  rw [anti_apply, anti_apply, hσ, ← neg_div, neg_sub]

theorem anti_anti (hσ : Function.Involutive σ) (x : Msg ι) : anti σ (anti σ x) = anti σ x := by
  funext i
  rw [anti_apply, anti_swap σ hσ]
  ring

variable [Fintype ι]

/-- Sum over both ordered input configurations, keeping the output fixed. -/
def contract (K : Kernel ι) : Msg ι →ₗ[ℝ] Msg ι →ₗ[ℝ] Msg ι :=
  LinearMap.mk₂ ℝ (fun x y k => ∑ i, ∑ j, x i * y j * K i j k)
    (by intros; funext k; simp only [Pi.add_apply, add_mul, sum_add_distrib])
    (by intros; funext k; simp only [Pi.smul_apply, smul_eq_mul, mul_assoc, mul_sum])
    (by intros; funext k; simp only [Pi.add_apply, mul_add, add_mul, sum_add_distrib])
    (by intros; funext k; simp only [Pi.smul_apply, smul_eq_mul, mul_assoc, mul_sum, mul_left_comm])

theorem contract_apply (K : Kernel ι) (x y : Msg ι) (k : ι) :
    contract K x y k = ∑ i, ∑ j, x i * y j * K i j k := rfl

/-- Bilinear operator returning the antisymmetric output message. -/
def B (K : Kernel ι) : Msg ι →ₗ[ℝ] Msg ι →ₗ[ℝ] Msg ι := (contract K).compr₂ (anti σ)

theorem B_apply (K : Kernel ι) (x y : Msg ι) : B σ K x y = anti σ (contract K x y) := rfl

variable {σ} {K : Kernel ι}

theorem contract_rev_left (h : Equivariant σ K) (x y : Msg ι) :
    contract K (x ∘ σ) y = contract K x y ∘ σ := by
  funext k
  simp only [Function.comp_apply, contract_apply]
  refine Fintype.sum_bijective σ h.involutive.bijective _ _ fun i => ?_
  simp only [h.left, h.involutive k]

theorem contract_rev_right (h : Equivariant σ K) (x y : Msg ι) :
    contract K x (y ∘ σ) = contract K x y ∘ σ := by
  funext k
  simp only [Function.comp_apply, contract_apply]
  refine sum_congr rfl fun i _ => Fintype.sum_bijective σ h.involutive.bijective _ _ fun j => ?_
  rw [h.right, h.involutive k]

theorem contract_exchange (h : Equivariant σ K) (x y : Msg ι) :
    contract K y x = contract K x y ∘ σ := by
  funext k
  simp only [Function.comp_apply, contract_apply]
  rw [sum_comm]
  refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
  rw [h.exchange i j, mul_comm (y j)]

/-- Projecting either input alone already projects the output. -/
theorem contract_anti_left (h : Equivariant σ K) (x y : Msg ι) :
    contract K (anti σ x) y = anti σ (contract K x y) := by
  rw [anti_eq, map_smul, map_sub, LinearMap.smul_apply, LinearMap.sub_apply,
    contract_rev_left h, anti_eq]

theorem contract_anti_right (h : Equivariant σ K) (x y : Msg ι) :
    contract K x (anti σ y) = anti σ (contract K x y) := by
  rw [anti_eq, map_smul, map_sub, contract_rev_right h, anti_eq]

/-- The antisymmetric output is the *unprojected* contraction of the two
antisymmetric parts. In particular no symmetric component contributes. -/
theorem B_factor (h : Equivariant σ K) (x y : Msg ι) :
    B σ K x y = contract K (anti σ x) (anti σ y) := by
  rw [B_apply, contract_anti_left h, contract_anti_right h, anti_anti σ h.involutive]

theorem B_anti (h : Equivariant σ K) (x y : Msg ι) :
    B σ K (anti σ x) (anti σ y) = B σ K x y := by
  rw [B_factor h, anti_anti σ h.involutive, anti_anti σ h.involutive, ← B_factor h]

theorem B_exchange (h : Equivariant σ K) (x y : Msg ι) : B σ K y x = -B σ K x y := by
  rw [B_apply, contract_exchange h, B_apply]
  funext k
  simp only [anti_apply, Function.comp_apply, h.involutive k, Pi.neg_apply, ← neg_div, neg_sub]

theorem B_isAlt (h : Equivariant σ K) : (B σ K).IsAlt := by
  intro x
  funext k
  have hs : contract K x x k = contract K x x (σ k) := congrFun (contract_exchange h x x) k
  rw [B_apply, anti_apply, hs, sub_self, zero_div]
  rfl

/-- The concrete eight-factor gate, for any finite index type and any factor. -/
theorem orbit_gate (hσ : Function.Involutive σ) (F : Kernel ι) :
    (B σ (orbit σ F)).IsAlt ∧ ∀ x y, anti σ (contract (orbit σ F) x y) =
      contract (orbit σ F) (anti σ x) (anti σ y) :=
  ⟨B_isAlt (orbit_equivariant σ hσ F), B_factor (orbit_equivariant σ hσ F)⟩

section Pins
variable {α : Type*}

/-- In the three-pin version the third pin stays in its own slot. -/
def swap12 (p : α × α × α) : α × α × α := (p.2.1, p.1, p.2.2)

theorem swap12_involutive : Function.Involutive (swap12 (α := α)) := fun _ => rfl

variable [Fintype α]

theorem triple_gate (F : Kernel (α × α × α)) :
    (B swap12 (orbit swap12 F)).IsAlt ∧ ∀ x y, anti swap12 (contract (orbit swap12 F) x y) =
      contract (orbit swap12 F) (anti swap12 x) (anti swap12 y) :=
  orbit_gate swap12_involutive F

theorem pair_gate (F : Kernel (α × α)) :
    (B Prod.swap (orbit Prod.swap F)).IsAlt ∧ ∀ x y, anti Prod.swap (contract (orbit Prod.swap F) x y) =
      contract (orbit Prod.swap F) (anti Prod.swap x) (anti Prod.swap y) :=
  orbit_gate Prod.swap_swap F

end Pins
end NCV.OrbitIX
