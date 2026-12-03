import Std
set_option autoImplicit false
namespace ReverseFactorAction
-- The action is parameterized by a list of arbitrary functions, so the
-- ordering theorem does not require a field or invertible transfer.
def applyFactors {S : Type} (fs : List (S → S)) (z : S) : S :=
  fs.foldl (fun a f => f a) z

def emitOrder {S : Type} (fs : List (S → S)) : List (S → S) :=
  fs.reverse

def consumeOrder {S : Type} (carrier : List (S → S)) (z : S) : S :=
  applyFactors carrier.reverse z

theorem forward_order {S : Type} (fs : List (S → S)) (z : S) :
    consumeOrder (emitOrder fs) z = applyFactors fs z := by
  simp [consumeOrder, emitOrder]

-- The characteristic-two residue formula is deliberately expressed with
-- explicit ring-law hypotheses rather than a claim about a gate emitter.
theorem recover_regular {R : Type} (add mul : R → R → R) (zero one : R)
    (assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z))
    (unit : ∀ x, mul x one = x)
    (zeroadd : ∀ x, add x zero = x)
    (a s t f : R) (inverse : mul s t = one) (relation : f = add (mul a s) zero) :
    mul f t = a := by
  rw [relation, zeroadd, assoc, inverse, unit]

theorem undo_singular {R : Type} (add mul : R → R → R)
    (cancel : ∀ x y, add (add x y) x = y)
    (a f h : R) :
    add (add (mul a f) h) (mul a f) = h := cancel _ _

theorem norm_expansion (u v p q : Bool) :
    let a := Bool.xor p (v && q)
    let b := q
    Bool.xor (p && a) (u && (q && b)) =
      Bool.xor (p && p) (Bool.xor (v && (p && q)) (u && (q && q))) := by
  cases u <;> cases v <;> cases p <;> cases q <;> decide

theorem hmr_mask_linear (m a b : Bool) :
    (m && Bool.xor a b) = Bool.xor (m && a) (m && b) := by
  cases m <;> cases a <;> cases b <;> decide

theorem capacity (j s : Nat) (hj : j ≤ 10) (_hs : 2*s ≤ j) :
    12*(2*j+1-2*s)+j+24*(10-j) ≤ 262 := by omega

theorem independent_application_budget :
    295*42 = 12390 ∧ 245*42 = 10290 ∧
    63*42+295*42 > 12390 ∧ 613+262+24=899 := by decide

#print axioms forward_order
#print axioms recover_regular
#print axioms undo_singular
#print axioms norm_expansion
#print axioms hmr_mask_linear
#print axioms capacity
#print axioms independent_application_budget
end ReverseFactorAction
