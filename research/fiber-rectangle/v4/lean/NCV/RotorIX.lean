import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.BigOperators.Ring.Finset

/-! The two-state rotor symmetry and a kernel-checked finite contraction.
The table of neighbors and the passage from graphs to these conditional sums
are given in Part IX, examples.tex.  Color labels here are 0, 1, 2. -/
namespace NCV.RotorIX
open Finset

theorem binary_swap {R : Type*} (f : Bool → Bool → Bool → R)
    (hc : ∀ a b c, f a b c = f b c a) (i j k : Bool) : f i j k = f j i k := by
  cases i <;> cases j <;> cases k <;> first | rfl | exact hc _ _ _ | exact (hc _ _ _).symm

theorem join_eq {R : Type*} [CommSemiring R] (F G : Bool → Bool → Bool → R)
    (B : Bool → Bool → R) (hc : ∀ a b c, F a b c = F b c a) :
    (∑ a, ∑ b, ∑ c, ∑ i, ∑ j, ∑ k, F a b c * G i j k * B a i * B b j * B c k) =
    (∑ a, ∑ b, ∑ c, ∑ i, ∑ j, ∑ k, F a b c * G i j k * B a j * B b i * B c k) := by
  rw [sum_comm]
  refine sum_congr rfl fun a _ => sum_congr rfl fun b _ => sum_congr rfl fun c _ =>
    sum_congr rfl fun i _ => sum_congr rfl fun j _ => sum_congr rfl fun k _ => ?_
  rw [binary_swap F hc, mul_right_comm (_ * _) (B b i) (B a j)]

def sum3 (f : Nat → Nat) := f 0 + f 1 + f 2

def B (a b : Nat) := if a = 1 ∨ b = 1 ∨ (a = 0 ∧ b = 0) then 1 else 0

def N (a b c : Nat) := sum3 fun t => B a t * B b t * B c t

def rotor (a b c : Nat) := sum3 fun x => sum3 fun y => sum3 fun z => sum3 fun w =>
  N a x w * N b y w * N c z w * N a x z * N b y x * N c z y

def stator (a b c : Nat) := sum3 fun x => sum3 fun y => sum3 fun z =>
  N a x y * N b x y * N a x z * N c y z * N b c z

def close (R T : Nat → Nat → Nat → Nat) :=
  sum3 fun a => sum3 fun b => sum3 fun c => sum3 fun i => sum3 fun j => sum3 fun k =>
    R a b c * T i j k * B a i * B b j * B c k

def table (R : Nat → Nat → Nat → Nat) :=
  [R 0 1 2, R 0 2 1, R 1 0 2, R 1 2 0, R 2 0 1, R 2 1 0]

theorem distinct_table : table rotor = [547,544,544,547,547,544] ∧
    table stator = [109,104,120,115,115,114] := by decide +kernel

set_option maxHeartbeats 3000000 in
theorem gap24 : close rotor stator = 84925102 ∧
    close rotor (fun i j k => stator j i k) = 84925105 := by decide +kernel

set_option maxHeartbeats 3000000 in
theorem gap26 : close rotor rotor = 387389922 ∧
    close rotor (fun i j k => rotor j i k) = 387389949 := by decide +kernel
end NCV.RotorIX
