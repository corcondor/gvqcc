import Init.Omega

namespace NormPhaseReduction

/-- A prefix AND split shares its product across both descendants. -/
theorem split_prefix (p x : Bool) :
    (p ^^ (p && x)) = (p && !x) := by
  cases p <;> cases x <;> rfl

theorem measurement_repayment (initial measured left right : Bool) :
    (initial ^^ (measured && (left && right))) ^^ (measured && left && right) =
      initial := by
  cases initial <;> cases measured <;> cases left <;> cases right <;> decide

def thresholdCount (stride count : Nat) : Nat → Nat
  | 0 => 0
  | n+1 => thresholdCount stride count n + if (n+1)*stride ≤ count then 1 else 0

theorem threshold_count (stride count bound : Nat) (positive : 0<stride) :
    thresholdCount stride count bound = min bound (count / stride) := by
  induction bound with
  | zero => simp [thresholdCount]
  | succ n ih =>
    rw [thresholdCount, ih]
    have test : n+1 ≤ count/stride ↔ (n+1)*stride ≤ count :=
      Nat.le_div_iff_mul_le positive
    by_cases hi : n+1 ≤ count/stride
    · rw [ite_eq_left (test.mp hi), Nat.min_eq_left (show n ≤ count/stride by omega),
        Nat.min_eq_left hi]
    · rw [ite_eq_right (fun hj => hi (test.mpr hj)),
        Nat.min_eq_right (show count/stride ≤ n by omega),
        Nat.min_eq_right (show count/stride ≤ n+1 by omega)]
      omega

/-- The parity of passed thresholds spaced by 2^bit is that binary digit. -/
theorem threshold_digit (count bit : Nat) (within : count≤35) :
    thresholdCount (2^bit) count 35 % 2 = (count / 2^bit) % 2 := by
  have h : 0 < (2 : Nat)^bit := Nat.pow_pos (by decide)
  have hq := Nat.div_le_self count (2^bit)
  rw [threshold_count _ _ _ h, Nat.min_eq_right (show count/(2^bit) ≤ 35 by omega)]

section Trace
variable {K : Type} [Add K] [Mul K]
variable [Std.Associative (α := K) (· + ·)] [Std.Commutative (α := K) (· + ·)]
variable [Std.Associative (α := K) (· * ·)] [Std.Commutative (α := K) (· * ·)]

omit [Std.Associative (α := K) (· + ·)]
  [Std.Associative (α := K) (· * ·)] [Std.Commutative (α := K) (· * ·)] in
theorem derivative_in_fixed_field
    (bar : K → K) (a y yi : K)
    (add : ∀ x z : K, bar (x+z)=bar x+bar z)
    (mul : ∀ x z : K, bar (x*z)=bar x*bar z)
    (inv : ∀ x : K, bar (bar x)=x)
    (conj : bar y=yi) (back : bar yi=y) :
    bar (a*y+bar a*yi)=a*y+bar a*yi := by
  rw [add, mul, mul, inv, conj, back]
  exact Std.Commutative.comm (op := (· + ·)) _ _

omit [Std.Associative (α := K) (· * ·)] [Std.Commutative (α := K) (· * ·)] in
theorem quartic_center_in_fixed_field
    (bar : K → K) (a b c y yi : K)
    (add : ∀ x z : K, bar (x+z)=bar x+bar z)
    (mul : ∀ x z : K, bar (x*z)=bar x*bar z)
    (inv : ∀ x : K, bar (bar x)=x)
    (conj : bar y=yi) (back : bar yi=y) (mid : bar c=c) :
    bar (a*(y*y)+b*y+c+bar b*yi+bar a*(yi*yi)) =
         a*(y*y)+b*y+c+bar b*yi+bar a*(yi*yi) := by
  simp only [add,mul,inv,conj,back,mid]
  ac_rfl

/-- The center coefficient of the signed-moment quartic can be formed
    directly from two norms, without dividing by the first moment. -/
theorem signed_middle_numerator [Zero K]
    (leftDist : ∀ x y z : K, x*(y+z)=x*y+x*z)
    (selfAdd : ∀ x : K, x+x=0) (addZero : ∀ x : K, x+0=x)
    (s sb r rb : K) :
    r*(sb*sb+s*rb) + sb*(s*s+sb*r) = s*(r*rb+s*sb) := by
  calc
    r*(sb*sb+s*rb)+sb*(s*s+sb*r) =
      s*(r*rb+s*sb)+(r*(sb*sb)+r*(sb*sb)) := by
        simp only [leftDist]
        ac_rfl
    _ = _ := by rw [selfAdd,addZero]

omit [Add K] [Std.Associative (α := K) (· + ·)] [Std.Commutative (α := K) (· + ·)] in
/-- The cofactor scale from the leading and constant cofactors needs
    no division; this proves reciprocal leading and constant entries. -/
theorem cofactor_gauge_leading
    (bar : K → K) (d4 d0 g : K)
    (mul : ∀ x z : K, bar (x*z)=bar x*bar z)
    (inv : ∀ x : K, bar (bar x)=x)
    (injective_sq : ∀ {a b : K}, a*a=b*b → a=b)
    (scale : g*g=bar d0*bar d4)
    (sameNorm : d0*bar d0=d4*bar d4) :
    bar (d4*g)=d0*g := by
  apply injective_sq
  have bar_scale := congrArg bar scale
  simp only [mul,inv] at bar_scale
  calc
    bar (d4*g)*bar (d4*g) = ((d4*bar d4)*d0)*bar d4 := by
      rw [mul]
      calc
        (bar d4*bar g)*(bar d4*bar g) =
          (bar g*bar g)*(bar d4*bar d4) := by ac_rfl
        _ = _ := by rw [bar_scale]; ac_rfl
    _ = ((d0*bar d0)*d0)*bar d4 := by rw [← sameNorm]
    _ = (d0*g)*(d0*g) := by
      calc
        ((d0*bar d0)*d0)*bar d4 = (d0*d0)*(bar d0*bar d4) := by ac_rfl
        _ = _ := by rw [← scale]; ac_rfl

end Trace

theorem inverse_chain_indices :
    (1+2=3) ∧ (2*3+1=7) ∧ (4*7+3=31) ∧ (2*31=62) := by decide

theorem published_count_costs :
    63*6*5=1890 ∧ 63*5*5+(2+4+8+16+32)=1637 ∧ 63*(35*6-1)=13167 := by decide

#print axioms NormPhaseReduction.split_prefix
#print axioms NormPhaseReduction.measurement_repayment
#print axioms NormPhaseReduction.threshold_count
#print axioms NormPhaseReduction.threshold_digit
#print axioms NormPhaseReduction.derivative_in_fixed_field
#print axioms NormPhaseReduction.quartic_center_in_fixed_field
#print axioms NormPhaseReduction.signed_middle_numerator
#print axioms NormPhaseReduction.cofactor_gauge_leading
#print axioms NormPhaseReduction.inverse_chain_indices
#print axioms NormPhaseReduction.published_count_costs

end NormPhaseReduction
