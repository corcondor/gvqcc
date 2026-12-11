/- Local algebra behind the square-root Wronskian phase. -/

theorem traceTransposeSqrt {K : Type}
    (mul : K → K → K) (sq rt : K → K) (trace : K → Bool)
    (sq_mul : ∀ a b, sq (mul a b) = mul (sq a) (sq b))
    (inverseFrobenius : ∀ b, sq (rt b) = b)
    (traceSq : ∀ x, trace (sq x) = trace x)
    (mask value : K) :
    trace (mul mask (rt value)) = trace (mul (sq mask) value) := by
  calc
    trace (mul mask (rt value)) = trace (sq (mul mask (rt value))) := (traceSq _).symm
    _ = trace (mul (sq mask) (sq (rt value))) := congrArg trace (sq_mul _ _)
    _ = trace (mul (sq mask) value) := congrArg (fun b => trace (mul (sq mask) b)) (inverseFrobenius _)

theorem wronskianAtRoot {K : Type}
    (add mul : K → K → K) (zero : K)
    (zero_mul : ∀ x, mul zero x = zero)
    (add_zero : ∀ x, add x zero = x)
    (d n dPrime nPrime : K) (root : d = zero) :
    add (mul dPrime n) (mul d nPrime) = mul dPrime n := by
  rw [root, zero_mul, add_zero]

theorem commonFactorCancelsInSqrt {K : Type}
    (mul : K → K → K) (sq rt : K → K)
    (sq_mul : ∀ a b, sq (mul a b) = mul (sq a) (sq b))
    (inverseFrobenius : ∀ x, sq (rt x) = x)
    (sq_inj : ∀ {a b}, sq a = sq b → a = b)
    (padding differentiatedProduct : K) :
    rt (mul (sq padding) differentiatedProduct) = mul padding (rt differentiatedProduct) := by
  apply sq_inj
  rw [inverseFrobenius, sq_mul, inverseFrobenius]

#print axioms traceTransposeSqrt
#print axioms wronskianAtRoot
#print axioms commonFactorCancelsInSqrt
