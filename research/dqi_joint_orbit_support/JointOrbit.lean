import Std

namespace JointOrbit
def vadd {n : Nat} (a b : Fin n → Bool) : Fin n → Bool :=
  fun i => Bool.xor (a i) (b i)

theorem fixedInvariant {n : Nat} (L : (Fin n → Bool) → Fin n → Bool)
    (hadd : ∀ a b, L (vadd a b) = vadd (L a) (L b))
    (lam mu d : Fin n → Bool) :
    vadd (vadd lam (L d)) (L (vadd mu d)) = vadd lam (L mu) := by
  rw [hadd]
  funext i
  unfold vadd
  cases lam i <;> cases L d i <;> cases L mu i <;> rfl

def cost (n s special : Nat) : Nat := 11 * (n - s + special)

theorem gainOne (n old new oldSpecial newSpecial : Nat)
    (h : old + 1 ≤ new) (hn : new ≤ n)
    (h0 : oldSpecial ≤ 1) (h1 : newSpecial ≤ 1) :
    cost n new newSpecial ≤ cost n old oldSpecial := by
  unfold cost
  omega

theorem gainTwo (n old new oldSpecial newSpecial : Nat)
    (h : old + 2 ≤ new) (hn : new ≤ n)
    (h0 : oldSpecial ≤ 1) (h1 : newSpecial ≤ 1) :
    cost n new newSpecial + 11 ≤ cost n old oldSpecial := by
  unfold cost
  omega

def support : List Bool → Nat
  | [] => 0
  | b :: bs => (if b then 1 else 0) + support bs

theorem supportBound (xs : List Bool) : support xs ≤ xs.length := by
  induction xs with
  | nil => simp [support]
  | cons b bs ih => cases b <;> simp [support] <;> omega

theorem exactAdmission (old candidate : List Bool) (s0 s1 : Nat)
    (hlen : old.length = candidate.length)
    (h : support old + 2 ≤ support candidate)
    (h0 : s0 ≤ 1) (h1 : s1 ≤ 1) :
    cost old.length (support candidate) s1 + 11 ≤
      cost old.length (support old) s0 := by
  apply gainTwo
  · exact h
  · rw [hlen]
    exact supportBound candidate
  · exact h0
  · exact h1

#print axioms fixedInvariant
#print axioms gainOne
#print axioms gainTwo
#print axioms supportBound
#print axioms exactAdmission
end JointOrbit
