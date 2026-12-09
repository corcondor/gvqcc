import Init.Omega

namespace FusedPade
universe u v

section Adjoint
variable {S : Type u} {D : Type v}

def phaseStream (step : S → S) (pairing : D → S → Bool) : S → List D → Bool
  | _, [] => false
  | s, c :: cs => pairing c s ^^ phaseStream step pairing (step s) cs

def adjointSum (zero : D) (add : D → D → D) (transpose : D → D) : List D → D
  | [] => zero
  | c :: cs => add c (transpose (adjointSum zero add transpose cs))

theorem phaseStream_eq_adjointSum
    (step : S → S) (transpose : D → D) (pairing : D → S → Bool)
    (zero : D) (add : D → D → D)
    (pairZero : ∀ s, pairing zero s = false)
    (pairAdd : ∀ a b s, pairing (add a b) s = (pairing a s ^^ pairing b s))
    (transposeLaw : ∀ d s, pairing (transpose d) s = pairing d (step s))
    (cs : List D) (s : S) :
    phaseStream step pairing s cs = pairing (adjointSum zero add transpose cs) s := by
  induction cs generalizing s with
  | nil => exact (pairZero s).symm
  | cons c cs ih =>
    simp only [phaseStream, adjointSum, pairAdd, transposeLaw, ih]

def iterate (step : S → S) : Nat → S → S
  | 0, s => s
  | n+1, s => iterate step n (step s)

theorem closed_phase_stream
    (step : S → S) (pairing : D → S → Bool) (s : S) (cs : List D) (initial : Bool)
    (cycle : iterate step cs.length s = s) :
    (iterate step cs.length s, initial ^^ phaseStream step pairing s cs) =
      (s, initial ^^ phaseStream step pairing s cs) := by
  rw [cycle]

end Adjoint

section Arithmetic

variable {F : Type u}

theorem continuant_denominator (add mul : F → F → F) (one : F)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (dist : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c))
    (unit : ∀ a, mul a one = a)
    (q p zPower d dInv : F) (isInverse : mul dInv d = one) :
    mul (add q (mul (mul zPower p) dInv)) d =
      add (mul q d) (mul zPower p) := by
  rw [dist, assoc, isInverse, unit]

theorem continuant_numerator (mul : F → F → F)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (z prevPower c d : F)
    (comm : mul z c = mul c z) :
    mul z (mul (mul c prevPower) d) = mul (mul c (mul z prevPower)) d := by
  rw [← assoc, ← assoc z c prevPower, comm, assoc c z prevPower]

theorem guarded_scale_cleanup (add mul : F → F → F)
    (zero one : F) (assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z))
    (oneMul : ∀ x, mul one x = x) (selfAdd : ∀ x, add x x = zero)
    (x factor reciprocal : F) (correct : mul reciprocal factor = one) :
    (mul factor x, add x (mul reciprocal (mul factor x))) = (mul factor x, zero) := by
  rw [← assoc, correct, oneMul, selfAdd]

theorem pivot_storage (start k capacity : Nat) (hk : 0 < k)
    (bound : k ≤ capacity) :
    start + (k-1) < start+2*k ∧
      start+2*k+2*(capacity-k) = start+2*capacity := by
  omega

-- The companion update splits its 35 terms between the old and new block.
theorem transport_indices (i j width : Nat)
    (jpos : 0 < j) (jw : j ≤ width) :
    (j ≤ i → width+i-j = width+(i-j) ∧ i-j < i) ∧
    (i < j → width+i-j < width) := by
  omega

theorem hmr_bilinear_correction (phase measured left right : Bool) :
    (phase ^^ (measured && (left && right))) ^^ (measured && left && right) = phase := by
  cases phase <;> cases measured <;> cases left <;> cases right <;> decide

theorem phase_width_and_cycle :
    12*70+49 = 889 ∧ 35*117 = 4095 ∧ (3*5*17=255) := by decide

end Arithmetic


section Powers
variable {F : Type u}

def powWord (one : F) (mul : F → F → F) (x : F) : Nat → F
  | 0 => one
  | n+1 => mul (powWord one mul x n) x

private theorem powWord_add (one : F) (mul : F → F → F)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (unit : ∀ a, mul a one = a)
    (x : F) (n m : Nat) :
    mul (powWord one mul x n) (powWord one mul x m) = powWord one mul x (n+m) := by
  induction m with
  | zero => exact unit _
  | succ m ih => rw [powWord, ← assoc, ih, Nat.add_succ, powWord]

private theorem powWord_comp (one : F) (mul : F → F → F)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (unit : ∀ a, mul a one = a)
    (x : F) (n m : Nat) :
    powWord one mul (powWord one mul x n) m = powWord one mul x (n*m) := by
  induction m with
  | zero => simp only [Nat.mul_zero, powWord]
  | succ m ih =>
    rw [powWord, ih, powWord_add one mul assoc unit, Nat.mul_succ]

-- In the ring of series modulo z^70, a unit H with H(0)=1 has H^256=1.
-- This algebraic lemma checks the actual three-factor in-place schedule.
theorem three_frobenius_factors_are_reciprocal (one : F) (mul : F → F → F)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (unit : ∀ a, mul a one = a) (leftUnit : ∀ a, mul one a = a)
    (x : F) (truncated : powWord one mul x 256 = one) :
    let u1 := mul x (powWord one mul x 2)
    let u2 := mul u1 (powWord one mul u1 4)
    let u3 := mul u2 (powWord one mul u2 16)
    mul u3 x = one := by
  have lift (n m : Nat) :
      mul (powWord one mul x n) (powWord one mul (powWord one mul x n) m) =
        powWord one mul x (n*(m+1)) := by
    rw [powWord_comp one mul assoc unit, powWord_add one mul assoc unit, Nat.mul_succ,
        Nat.add_comm n (n*m)]
  have first : mul x (powWord one mul x 2) = powWord one mul x 3 := by
    have hx : powWord one mul x 1 = x := leftUnit x
    simpa only [hx] using lift 1 2
  dsimp only
  rw [first, lift 3 4, lift 15 16]
  exact truncated

theorem supported_root_is_periodic (one : F) (mul : F → F → F)
    (assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (unit : ∀ a, mul a one = a)
    (x : F) (order : powWord one mul x 4095 = one) (i : Nat) :
    powWord one mul x (i+4095) = powWord one mul x i := by
  rw [← powWord_add one mul assoc unit, order, unit]

end Powers

#print axioms three_frobenius_factors_are_reciprocal
#print axioms supported_root_is_periodic
#print axioms phaseStream_eq_adjointSum
#print axioms closed_phase_stream
#print axioms continuant_denominator
#print axioms continuant_numerator
#print axioms guarded_scale_cleanup
#print axioms pivot_storage
#print axioms transport_indices
#print axioms hmr_bilinear_correction
#print axioms phase_width_and_cycle

end FusedPade
