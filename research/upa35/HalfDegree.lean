import Init

/- Conditional algebraic step in the half-degree identity. Polynomial
   splitting, coprimality, and the entire decoder are not formalized here. -/
structure DistributiveCommutativeMultiplication (α : Type) where
  add : α → α → α
  mul : α → α → α
  one : α
  assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  distrib : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c)

theorem inverse_from_half_degree_bezout {α : Type}
    (r : DistributiveCommutativeMultiplication α) (a b u v x xi : α)
    (hrelation : u = r.mul x v)
    (hbezout : r.add (r.mul a u) (r.mul b v) = r.one)
    (hxinverse : r.mul xi x = r.one) :
    r.mul (r.add a (r.mul xi b)) (r.mul x v) = r.one := by
  have term : r.mul (r.mul xi b) (r.mul x v) = r.mul b v := by
    calc
      r.mul (r.mul xi b) (r.mul x v) = r.mul xi (r.mul b (r.mul x v)) := r.assoc _ _ _
      _ = r.mul xi (r.mul (r.mul b x) v) := by rw [r.assoc b x v]
      _ = r.mul xi (r.mul (r.mul x b) v) := by rw [r.comm b x]
      _ = r.mul xi (r.mul x (r.mul b v)) := by rw [r.assoc x b v]
      _ = r.mul (r.mul xi x) (r.mul b v) := (r.assoc _ _ _).symm
      _ = r.mul b v := by rw [hxinverse, r.one_mul]
  rw [r.distrib, term, ← hrelation]
  exact hbezout

#print axioms inverse_from_half_degree_bezout
