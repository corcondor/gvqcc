import Lean
set_option autoImplicit false
set_option maxHeartbeats 0
namespace VirtualSquare
theorem twice_scale {S : Type} (mul : S → S → S)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (a x : S) : mul a (mul a x) = mul (mul a a) x :=
  (assoc a a x).symm

theorem square_inverse {S : Type} (mul : S → S → S) (one : S)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (one_mul : ∀ a, mul one a = a)
    (a b : S) (h : mul a b = one) :
    mul (mul a a) (mul b b) = one := by
  calc
    mul (mul a a) (mul b b) = mul a (mul a (mul b b)) := assoc a a (mul b b)
    _ = mul a (mul (mul a b) b) := by rw [assoc a b b]
    _ = one := by rw [h, one_mul, h]

theorem inverse_unique {S : Type} (mul : S → S → S) (one : S)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (one_mul : ∀ a, mul one a = a) (mul_one : ∀ a, mul a one = a)
    (a b c : S) (hb : mul a b = one) (hc : mul c a = one) : b = c := by
  calc
    b = mul one b := (one_mul b).symm
    _ = mul (mul c a) b := by rw [hc]
    _ = mul c (mul a b) := assoc c a b
    _ = c := by rw [hb, mul_one]

theorem square_reciprocal_scale {S : Type} (mul : S → S → S) (one : S)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (one_mul : ∀ a, mul one a = a) (mul_one : ∀ a, mul a one = a)
    (a b c x : S) (hb : mul a b = one)
    (hc : mul c (mul a a) = one) :
    mul b (mul b x) = mul c x := by
  have hs := square_inverse mul one assoc one_mul a b hb
  have he := inverse_unique mul one assoc one_mul mul_one (mul a a) (mul b b) c hs hc
  rw [← assoc b b x, he]

-- Coordinate relabelling is conjugation by an invertible map.
theorem conjugate_comp {S : Type} (p q f g : S → S)
    (h : ∀ x, q (p x) = x) (x : S) :
    p (f (q (p (g (q x))))) = p (f (g (q x))) := by rw [h]

def disjoint (a b : List Nat) : Bool := a.all (fun i => !(b.contains i))
def cw : List Nat := [0,2,35] ++ (List.range 15).map (fun n => 38+2*n)
def cr : List Nat := 1::cw
theorem exact_crossing_403_422 :
    (disjoint [36] (cr ++ cw) && disjoint cw [1,36]) = true := by decide
theorem additional_paid : (2-1 : Nat)*42*2=84 := by decide
theorem stage_paid : (78800 : Nat)-42=78758 := by decide
theorem total_paid : (80648-78758 : Nat)*2=3780 := by decide
theorem profile34 : (223841 : Nat)-84=223757 := by decide
theorem profile33 : (228225 : Nat)-84=228141 := by decide
theorem profile30 : (243453 : Nat)-84=243369 := by decide
theorem profile26 : (274497 : Nat)-84=274413 := by decide
#print axioms twice_scale
#print axioms square_inverse
#print axioms inverse_unique
#print axioms square_reciprocal_scale
#print axioms conjugate_comp
#print axioms exact_crossing_403_422
#print axioms additional_paid
#print axioms stage_paid
#print axioms total_paid
#print axioms profile34
#print axioms profile33
#print axioms profile30
#print axioms profile26
end VirtualSquare
