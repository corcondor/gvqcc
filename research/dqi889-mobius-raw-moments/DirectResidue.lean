import Init.Omega

namespace DirectResidue

section Field
variable {F : Type}
variable [Add F] [Mul F] [Zero F]
variable [Std.Associative (α := F) (· + ·)] [Std.Commutative (α := F) (· + ·)]
variable [Std.Associative (α := F) (· * ·)] [Std.Commutative (α := F) (· * ·)]

def wronskian (a b da db : F) : F := a * db + b * da

/-- The bottom row is right-multiplied by [[0,1],[1,q]].
    The crossed derivative terms cancel in characteristic two. -/
theorem wronskian_step
    (leftDist : ∀ x y z : F, x * (y + z) = x*y + x*z)
    (rightDist : ∀ x y z : F, (x + y) * z = x*z + y*z)
    (selfAdd : ∀ x : F, x + x = 0) (addZero : ∀ x : F, x + 0 = x)
    (a b da db q dq : F) :
    wronskian b (a+q*b) db (da+(dq*b+q*db)) =
      wronskian a b da db + dq*(b*b) := by
  unfold wronskian
  calc
    b * (da + (dq*b+q*db)) + (a+q*b)*db =
      (a*db+b*da+dq*(b*b)) + ((q*b)*db+(q*b)*db) := by
        simp only [leftDist, rightDist]
        ac_rfl
    _ = _ := by rw [selfAdd, addZero]

omit [Std.Associative (α := F) (· + ·)] [Std.Commutative (α := F) (· + ·)] in
/-- At a pole the determinant-one identity implies a*P=1,
    and hence (a*D')⁻¹=P/D'. -/
theorem pole_residue
    [One F]
    (rightZero : ∀ x : F, x * 0 = 0)
    (addZero : ∀ x : F, x + 0 = x)
    (rightOne : ∀ x : F, x * 1 = x)
    (a dP p top deriv invDeriv invW : F)
    (det : a*p+0*top=1)
    (simple : deriv*invDeriv=1)
    (invert : invW*(wronskian a 0 dP deriv)=1) :
    invW = p*invDeriv := by
  have zeroLeft (x : F) : 0*x=0 := by
    calc
      0*x = x*0 := Std.Commutative.comm 0 x
      _ = 0 := rightZero x
  have ap : a*p=1 := by simpa only [zeroLeft, addZero] using det
  have iw : invW*(a*deriv)=1 := by
    simpa only [wronskian, zeroLeft, addZero] using invert
  have wTimesResidue : (a*deriv)*(p*invDeriv)=1 := by
    calc
      (a*deriv)*(p*invDeriv) = (a*p)*(deriv*invDeriv) := by ac_rfl
      _ = 1 := by rw [ap, simple, rightOne]
  calc
    invW = invW*1 := (rightOne _).symm
    _ = invW*((a*deriv)*(p*invDeriv)) := by rw [wTimesResidue]
    _ = (invW*(a*deriv))*(p*invDeriv) := by ac_rfl
    _ = p*invDeriv := by
      rw [iw]
      calc
        1*(p*invDeriv) = (p*invDeriv)*1 := Std.Commutative.comm 1 _
        _ = p*invDeriv := rightOne _

end Field

section Parity
variable {F : Type}
variable [Add F] [Mul F]
variable [Std.Associative (α := F) (· + ·)] [Std.Commutative (α := F) (· + ·)]
variable [Std.Associative (α := F) (· * ·)] [Std.Commutative (α := F) (· * ·)]

theorem parity_horner
    (leftDist : ∀ x y z : F, x*(y+z)=x*y+x*z) (q r x even odd : F) :
    q+x*(r+x*(even+x*odd))=(q+(x*x)*even)+x*(r+(x*x)*odd) := by
  simp only [leftDist]
  ac_rfl

end Parity

/-- The old and new cursor are exchanged by p+1-t at a pivot p. -/
theorem cursor_roundtrip (p start : Nat) (h : 2*start ≤ p) :
    p+1-(p+1-start)=start ∧ start < p+1-start ∧
    start+(p+1-start)-1=p := by omega

/-- A post-extraction event is determined by its last two block ends. -/
theorem unique_event (previous next p q : Nat)
    (hp : previous+next=p+1) (hq : previous+next=q+1) : p=q := by
  omega

def swapPair {A : Type} (u : A × A) : A × A := (u.2,u.1)

theorem padding_swaps {A : Type} (u : A × A) : swapPair (swapPair u)=u := by
  cases u
  rfl

/-- Compute/XOR into an occupied result bank, phase, and erase.
    The old result-bank value cancels under a binary linear pairing. -/
theorem masked_phase_difference
    (f : Bool) (pair : Bool → Bool → Bool) (old delta : Bool)
    (lin : pair (old ^^ delta) f = (pair old f ^^ pair delta f)) :
    pair old f ^^ pair (old ^^ delta) f = pair delta f := by
  rw [lin]
  cases pair old f <;> cases pair delta f <;> rfl

theorem guarded_phase_off_support (old delta : Bool) :
    (false && old) ^^ (false && (old ^^ delta)) = false := by
  rfl

/-- A clean computation followed by its inverse restores all data for any phase. -/
theorem clean_compute_phase {S : Type} (forward backward : S → S)
    (leftInverse : ∀ x, backward (forward x)=x)
    (phase : S → Bool) (input : S) (initial : Bool) :
    (backward (forward input), initial ^^ phase (forward input)) =
      (input, initial ^^ phase (forward input)) := by
  rw [leftInverse]

/-- A collision in an observation prevents its use as a restoration ABI. -/
theorem chart_collision {S O R : Type} (view : S → O) (raw : S → R) (a b : S)
    (collision : view a=view b) (different : raw a ≠ raw b) :
    ¬ ∃ restore : O → R, ∀ x, restore (view x)=raw x := by
  intro ⟨restore, correct⟩
  exact different ((correct a).symm.trans ((congrArg restore collision).trans (correct b)))

/-- The checked witness has distinct first raw words. -/
theorem rank_one_first_words : (230 : UInt16) ≠ (4010 : UInt16) := by decide

theorem width_and_group : 12*70+49=889 ∧ 3^2*5*7*13=4095 := by decide

theorem hmr_phase_correction (shot measurement left right : Bool) :
    (shot ^^ (measurement && (left && right))) ^^ (measurement && left && right) = shot := by
  cases shot <;> cases measurement <;> cases left <;> cases right <;> decide

#print axioms DirectResidue.wronskian_step
#print axioms DirectResidue.pole_residue
#print axioms DirectResidue.parity_horner
#print axioms DirectResidue.cursor_roundtrip
#print axioms DirectResidue.unique_event
#print axioms DirectResidue.padding_swaps
#print axioms DirectResidue.masked_phase_difference
#print axioms DirectResidue.guarded_phase_off_support
#print axioms DirectResidue.clean_compute_phase
#print axioms DirectResidue.chart_collision
#print axioms DirectResidue.rank_one_first_words
#print axioms DirectResidue.width_and_group
#print axioms DirectResidue.hmr_phase_correction

end DirectResidue
