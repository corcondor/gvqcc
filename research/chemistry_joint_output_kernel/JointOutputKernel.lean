import Std
namespace JointOutputKernel

structure Term where
  c : Bool
  a : Bool
  b : Bool
  db : Bool

def before (t : Term) : Bool := t.c && (t.a && t.b)
def after (t : Term) : Bool := t.c && (t.a && Bool.xor t.b t.db)
def diff (t : Term) : Bool := t.c && (t.a && t.db)

def total (f : Term → Bool) : List Term → Bool
  | [] => false
  | t :: ts => Bool.xor (f t) (total f ts)

theorem term_transport (t : Term) :
    after t = Bool.xor (before t) (diff t) := by
  cases t with
  | mk c a b db =>
    cases c <;> cases a <;> cases b <;> cases db <;> decide

theorem xor_interchange (a b c d : Bool) :
    Bool.xor (Bool.xor a b) (Bool.xor c d) =
      Bool.xor (Bool.xor a c) (Bool.xor b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

-- For an arbitrary list, no individual product needs to remain in the old span.
theorem sum_transport (ts : List Term) :
    total after ts = Bool.xor (total before ts) (total diff ts) := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    simp only [total]
    rw [term_transport, ih]
    exact xor_interchange _ _ _ _

theorem xor_repay (a r : Bool) : Bool.xor (Bool.xor a r) r = a := by
  cases a <;> cases r <;> decide

-- r is the affine remainder in a single observed output coordinate.
theorem affine_repayment (ts : List Term) (r : Bool)
    (h : total diff ts = r) :
    Bool.xor (total after ts) r = total before ts := by
  rw [sum_transport, h, xor_repay]

-- For an arbitrary measurement outcome: phase pullback of the same identity.
theorem phase_repayment (ts : List Term) (r m : Bool)
    (h : total diff ts = r) :
    (m && Bool.xor (total after ts) r) = (m && total before ts) := by
  rw [affine_repayment ts r h]

-- Exact criterion for deleting any group of coefficients.
-- L: quotient output map; P: group projection. Abstract F2 additive identities
-- apply to finite-field coordinates, packed care functions, and phase coordinates.
theorem remove_iff_kernel
    {V W G : Type}
    (addV : V → V → V) (addW : W → W → W) (addG : G → G → G)
    (zeroW : W) (zeroG : G) (L : V → W) (P : V → G)
    (hL : ∀ a b, L (addV a b) = addW (L a) (L b))
    (hP : ∀ a b, P (addV a b) = addG (P a) (P b))
    (hWself : ∀ a, addW a a = zeroW)
    (hWzero : ∀ a, addW a zeroW = a)
    (hGself : ∀ a, addG a a = zeroG)
    (hGzero : ∀ a, addG a zeroG = a)
    (x : V) :
    (∃ y, L y = L x ∧ P y = zeroG) ↔
      (∃ z, L z = zeroW ∧ P z = P x) := by
  constructor
  · intro h
    cases h with
    | intro y hy =>
      refine ⟨addV x y, ?_, ?_⟩
      · rw [hL, hy.1, hWself]
      · rw [hP, hy.2, hGzero]
  · intro h
    cases h with
    | intro z hz =>
      refine ⟨addV x z, ?_, ?_⟩
      · rw [hL, hz.1, hWzero]
      · rw [hP, hz.2, hGself]

#print axioms term_transport
#print axioms xor_interchange
#print axioms sum_transport
#print axioms xor_repay
#print axioms affine_repayment
#print axioms phase_repayment
#print axioms remove_iff_kernel
end JointOutputKernel
