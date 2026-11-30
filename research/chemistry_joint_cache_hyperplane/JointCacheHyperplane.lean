import Std
namespace JointCacheHyperplane
def bx (a b : Bool) : Bool := Bool.xor a b
def third (a b : Bool) : Bool := bx (bx a b) true
theorem third_left (a b : Bool) : (third a b && a) = (a && b) := by
  cases a <;> cases b <;> decide
theorem third_right (a b : Bool) : (third a b && b) = (a && b) := by
  cases a <;> cases b <;> decide
theorem masked_adjust (f r h : Bool) (hz : (f && h) = false) :
    (f && bx r h) = (f && r) := by
  cases f <;> cases r <;> cases h <;> simp_all [bx]
theorem support_necessary (a b f g : Bool)
    (heq : (f && g) = (a && b)) (hp : (a && b) = true) :
    bx f true = false := by
  cases f <;> cases g <;> simp_all [bx]
theorem support_coset {X : Type} (a b f g : X → Bool)
    (h : ∀ x, (f x && g x) = (a x && b x)) :
    ∀ x, (a x && b x) = true → bx (f x) true = false := by
  intro x hp
  exact support_necessary (a x) (b x) (f x) (g x) (h x) hp

-- A rank-two support kernel has four vectors: 0, 1+a, 1+b, a+b.
-- The hypothesis is a concrete linear algebra obligation, not assumed true
-- for arbitrary care sets or checked by a formal KMB interpreter.
theorem rigid_support_choices {X : Type} (C : (X → Bool) → Prop) (a b f g : X → Bool)
    (hfC : C (fun x => bx (f x) true))
    (hk : ∀ z : X → Bool, C z →
      (∀ x, (a x && b x) = true → z x = false) →
      z = (fun _ => false) ∨
      z = (fun x => bx (a x) true) ∨
      z = (fun x => bx (b x) true) ∨
      z = (fun x => bx (a x) (b x)))
    (heq : ∀ x, (f x && g x) = (a x && b x)) :
    f = (fun _ => true) ∨ f = a ∨ f = b ∨ f = (fun x => third (a x) (b x)) := by
  have h := hk (fun x => bx (f x) true) hfC (support_coset a b f g heq)
  rcases h with h0 | ha | hb | hab
  · left
    funext x
    have hh := congrFun h0 x
    cases hf : f x <;> simp_all [bx]
  · right; left
    funext x
    have hh := congrFun ha x
    cases hf : f x <;> cases hx : a x <;> simp_all [bx]
  · right; right; left
    funext x
    have hh := congrFun hb x
    cases hf : f x <;> cases hx : b x <;> simp_all [bx]
  · right; right; right
    funext x
    have hh := congrFun hab x
    cases hf : f x <;> cases hx : a x <;> cases hy : b x <;> simp_all [bx, third]

-- If a linear functional annihilates every spanning coordinate, it
-- annihilates their XOR combinations (general finite-list form).
def sumBits (xs : List Bool) : Bool := xs.foldr Bool.xor false
theorem zero_fold (xs : List Bool) (h : ∀ x ∈ xs, x = false) :
    sumBits xs = false := by
  induction xs with
  | nil => rfl
  | cons a as ih =>
    have ha : a = false := h a (by simp)
    have ht : ∀ x ∈ as, x = false := by
      intro x hx
      exact h x (by simp [hx])
    simp [sumBits, ha, show as.foldr Bool.xor false = false from ih ht]

#print axioms third_left
#print axioms third_right
#print axioms masked_adjust
#print axioms support_necessary
#print axioms support_coset
#print axioms rigid_support_choices
#print axioms zero_fold
end JointCacheHyperplane
