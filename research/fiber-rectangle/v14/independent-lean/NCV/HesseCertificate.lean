import Lean

/-!
# Exact Hesse qutrit certificate (core Lean, no Mathlib)
Unnormalized Hesse rays over Z[ω], ω²+ω+1=0.
Each ray has squared norm 2; all distinct pair products have squared modulus 1.
For a+bω, twice its real part is 2a-b. The normalized triple's real part
therefore equals `triple2Re / 16`.
All finite computations below use the kernel via `decide`, not native_decide.
-/
namespace NCV.HesseCertificate

abbrev ZOmega := Int × Int

def zadd (x y : ZOmega) : ZOmega := (x.1+y.1,x.2+y.2)
def zmul (x y : ZOmega) : ZOmega :=
  (x.1*y.1-x.2*y.2,x.1*y.2+x.2*y.1-x.2*y.2)
def zneg (x : ZOmega) : ZOmega := (-x.1,-x.2)
def zconj (x : ZOmega) : ZOmega := (x.1-x.2,-x.2)
def wPow (j : Nat) : ZOmega :=
  if j % 3 = 0 then (1,0) else if j % 3 = 1 then (0,1) else (-1,-1)

def ray (i k : Nat) : ZOmega :=
  if k = (i/3+1)%3 then (1,0)
  else if k = (i/3+2)%3 then zneg (wPow (i%3))
  else (0,0)

def innerTerm (i j k : Nat) : ZOmega := zmul (zconj (ray i k)) (ray j k)
def inner (i j : Nat) : ZOmega :=
  zadd (zadd (innerTerm i j 0) (innerTerm i j 1)) (innerTerm i j 2)
def absSq (x : ZOmega) : Int := (zmul x (zconj x)).1
def triple (i j k : Nat) : ZOmega := zmul (zmul (inner i j) (inner j k)) (inner k i)
def triple2Re (i j k : Nat) : Int := 2 * (triple i j k).1 - (triple i j k).2

set_option maxRecDepth 100000
set_option maxHeartbeats 0

theorem ray_norm : ∀ i : Fin 9, inner i i = (2,0) := by decide

theorem pair_overlap :
    ∀ i j : Fin 9, i < j → absSq (inner i j) = 1 := by decide

theorem triple_spectrum :
    ∀ i j k : Fin 9, i < j → j < k →
      triple2Re i j k = 1 ∨ triple2Re i j k = -2 := by decide

def tripleVals : List Int :=
  (List.range 9).flatMap fun i =>
    (List.range 9).flatMap fun j =>
      ((List.range 9).filter fun k => i < j && j < k).map fun k =>
        triple2Re i j k

theorem triples_count : tripleVals.length = 84 := by decide
theorem plus_count : (tripleVals.filter (· == 1)).length = 72 := by decide
theorem minus_count : (tripleVals.filter (· == -2)).length = 12 := by decide

/-- For each four-ray subset, 16 times tr(S³) is at most 232.
The constant term is 16(4+9), and the remaining four triple real parts
have six permutations each. This checks the exact arithmetic in the
qutrit obstruction; identification with matrix trace is a separate lemma. -/
def traceCube16 (a b c d : Nat) : Int :=
  208 + 6 * (triple2Re a b c + triple2Re a b d + triple2Re a c d + triple2Re b c d)

theorem trace_cube_certificate : ∀ a b c d : Fin 9,
    a < b → b < c → c < d → traceCube16 a b c d ≤ 232 := by decide

/-- A saturated residual rank below d permits one more successful row. -/
theorem row_budget_core {k d m r : Nat} (hk : 1 ≤ k) (hd : 0 < d)
    (hm : m ≤ (k - 1)*d + 1) (hr : r < d) :
    m + r ≤ k*d := by
  have h := congrArg (fun x : Nat => x*d) (Nat.sub_add_cancel hk)
  change (k - 1 + 1) * d = k * d at h
  rw [Nat.add_mul, Nat.one_mul] at h
  omega

end NCV.HesseCertificate

#print axioms NCV.HesseCertificate.ray_norm
#print axioms NCV.HesseCertificate.pair_overlap
#print axioms NCV.HesseCertificate.triple_spectrum
#print axioms NCV.HesseCertificate.triples_count
#print axioms NCV.HesseCertificate.plus_count
#print axioms NCV.HesseCertificate.minus_count
#print axioms NCV.HesseCertificate.trace_cube_certificate
#print axioms NCV.HesseCertificate.row_budget_core
