import Std

namespace GVQCC.GhostWidthLoan

def shear {A B : Type} (f : A → B → Bool) (a : A) (v : B → Bool) : B → Bool :=
  fun i => v i ^^ f a i

theorem shear_inv {A B : Type} (f : A → B → Bool) (a : A) (v : B → Bool) :
    shear f a (shear f a v) = v := by
  funext i
  unfold shear
  cases v i <;> cases f a i <;> rfl

theorem entry_zero {A B : Type} (f : A → B → Bool) (a : A) :
    shear f a (f a) = fun _ => false := by
  funext i
  unfold shear
  cases f a i <;> rfl

theorem zero_restore {A B : Type} (f : A → B → Bool) (a : A) :
    shear f a (fun _ => false) = f a := by
  funext i
  unfold shear
  cases f a i <;> rfl

def loanRun {A B : Type} (f : A → B → Bool)
    (back : A → A) (body : A → (B → Bool) → A × (B → Bool) × Bool)
    (a : A) : A × (B → Bool) × Bool :=
  let o := body a (shear f a (f a))
  (o.1, shear f (back o.1) o.2.1, o.2.2)

/-- Conditional exact loan on an arbitrary finite or infinite index set B.
The body premise includes the clean return and the phase bit of a fixed
measurement history. This does not prove either premise for Gray128. -/
theorem exact_loan {A B : Type} (f : A → B → Bool)
    (back : A → A) (body : A → (B → Bool) → A × (B → Bool) × Bool)
    (a y : A) (phase : Bool)
    (hbody : body a (fun _ => false) = (y, (fun _ => false), phase))
    (hback : back y = a) :
    loanRun f back body a = (y, f a, phase) := by
  unfold loanRun
  rw [entry_zero, hbody]
  change (y, shear f (back y) (fun _ => false), phase) = (y, f a, phase)
  rw [hback, zero_restore]

theorem cx_pullback (t a : Bool) :
    (t ^^ a) ^^ a = t := by
  cases t <;> cases a <;> rfl

theorem ccx_pullback (t a b : Bool) :
    (t ^^ (a && b)) ^^ (a && b) = t := by
  cases t <;> cases a <;> cases b <;> rfl

theorem anf_transport (t a b r : Bool) :
    ((t ^^ (a && b)) && r) = ((t && r) ^^ ((a && b) && r)) := by
  cases t <;> cases a <;> cases b <;> cases r <;> rfl

theorem hmr_repay (m a b p : Bool) :
    (p ^^ (m && (a && b))) ^^ (m && (a && b)) = p := by
  cases m <;> cases a <;> cases b <;> cases p <;> rfl

theorem paid_cap : 896 + 4 = (900 : Nat) := by decide

#print axioms shear_inv
#print axioms entry_zero
#print axioms zero_restore
#print axioms exact_loan
#print axioms cx_pullback
#print axioms ccx_pullback
#print axioms anf_transport
#print axioms hmr_repay
#print axioms paid_cap
end GVQCC.GhostWidthLoan
