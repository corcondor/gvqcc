import Std
set_option autoImplicit false
namespace WalshDual

def sign (b : Bool) : Int := if b then -1 else 1
def bit (b : Bool) : Int := if b then 1 else 0

theorem parity_character (a b : Bool) :
    sign (Bool.xor a b) = sign a * sign b := by
  cases a <;> cases b <;> decide

theorem parity_indicator (a : Bool) :
    2 * bit a = 1 - sign a := by
  cases a <;> decide

theorem rank_two_indicator (a b : Bool) :
    4 * bit (a && b) = 1 - sign a - sign b + sign (Bool.xor a b) := by
  cases a <;> cases b <;> decide

theorem affine_coset_indicator (a b u v : Bool) :
    4 * bit (!(Bool.xor a u) && !(Bool.xor b v)) =
      1 + sign a * sign u + sign b * sign v +
        sign (Bool.xor a b) * sign (Bool.xor u v) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

def wsum (xs : List (Bool × Int)) : Int :=
    (xs.map (fun p => bit p.1 * p.2)).sum
def charsum (xs : List (Bool × Int)) : Int :=
    (xs.map (fun p => sign p.1 * p.2)).sum
def weight (xs : List (Bool × Int)) : Int :=
    (xs.map Prod.snd).sum

theorem weighted_parity (xs : List (Bool × Int)) :
    2 * wsum xs = weight xs - charsum xs := by
  induction xs with
  | nil => decide
  | cons p xs ih =>
    rcases p with ⟨b, w⟩
    cases b <;> simp [wsum, charsum, weight, bit, sign] at ih ⊢ <;> omega

#print axioms parity_character
#print axioms parity_indicator
#print axioms rank_two_indicator
#print axioms affine_coset_indicator
#print axioms weighted_parity
end WalshDual
