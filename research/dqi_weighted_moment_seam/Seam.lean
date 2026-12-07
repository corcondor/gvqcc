import Lean
namespace WeightedMomentSeam

-- The rational numerator weighted by x has the same value as x*N at a root of P.
theorem weightedAtRoot {R : Type} (mul sub : R → R → R) (z x n q p nw : R)
    (hn : nw = sub (mul x n) (mul q p))
    (hp : p = z) (hmulzero : ∀ a, mul a z = z)
    (hsubzero : ∀ a, sub a z = a) : nw = mul x n := by
  rw [hn, hp, hmulzero, hsubzero]

-- A triangular coefficient update can be inverted in characteristic two.
theorem undoTriangularBit (s c : Bool) :
    Bool.xor (Bool.xor s c) c = s := by
  cases s <;> cases c <;> decide

-- Expand one classically controlled CZ against two mask contributions.
theorem dualMaskBit (g x a b : Bool) :
    (g && x && Bool.xor a b) =
      Bool.xor (g && x && a) (g && x && b) := by
  cases g <;> cases x <;> cases a <;> cases b <;> decide

-- Formal support bound for the second Euclid remainder of a Mobius transform
-- of X^35+1, conditional on the sparse half-polynomial support.
theorem sparseMiddle {R : Type} (add mul : R → R → R) (z u v : R)
    (a b : Nat → R) (i : Nat) (hi : 3 ≤ i) (hj : i ≤ 15)
    (ha : ∀ k, k ≠ 0 → k ≠ 1 → k ≠ 16 → k ≠ 17 → a k = z)
    (hb : ∀ k, k ≠ 0 → k ≠ 1 → k ≠ 16 → k ≠ 17 → b k = z)
    (hm : ∀ r, mul r z = z) (hz : add z z = z) :
    add (a i) (add (mul u (b i)) (mul v (b (i-1)))) = z := by
  have h1 : a i = z := ha i (by omega) (by omega) (by omega) (by omega)
  have h2 : b i = z := hb i (by omega) (by omega) (by omega) (by omega)
  have h3 : b (i-1) = z := hb (i-1) (by omega) (by omega) (by omega) (by omega)
  rw [h1, h2, h3, hm, hm, hz, hz]

theorem budget : 286125 + 2 * 6174 = 298473 ∧
    298473 + 11526 = 309999 ∧ 298473 + 11527 = 310000 := by decide

#print axioms weightedAtRoot
#print axioms undoTriangularBit
#print axioms dualMaskBit
#print axioms sparseMiddle
#print axioms budget
end WeightedMomentSeam
