import Mathlib
namespace GVQCC.ParkedPivot

theorem zero_remainder_word {K : Type*} [Semiring K]
    (r : Polynomial K) (i : ℕ) (h : r.natDegree < i) :
    r.coeff i = 0 := Polynomial.coeff_eq_zero_of_natDegree_lt h

def park {K : Type*} (s : K × K) : K × K := (s.2,s.1)

theorem swap_clean_roundtrip {K : Type*} [Zero K] (u : K) :
    park (park (u, (0 : K))) = (u,0) := rfl

theorem restored_reciprocal {K S : Type*} [Field K]
    (a : K) (s : S) (F : K × S → K × S) (h : (F (a,s)).1 = a) :
    ((F (a,s)).1, (F (a,s)).2, park (park (a⁻¹,(0 : K)))) =
      (a,(F (a,s)).2,(a⁻¹,0)) := by simp [park,h]

#print axioms zero_remainder_word
#print axioms swap_clean_roundtrip
#print axioms restored_reciprocal
end GVQCC.ParkedPivot
