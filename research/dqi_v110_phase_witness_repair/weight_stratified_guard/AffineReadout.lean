import Std

namespace AffineReadout
abbrev Bits (n : Nat) := Fin n → Bool
def z {n : Nat} : Bits n := fun _ => false
def add {n : Nat} (a b : Bits n) : Bits n := fun j => Bool.xor (a j) (b j)

inductive Generated {n : Nat} (g : Bits n → Prop) : Bits n → Prop
  | zero : Generated g z
  | gen (x : Bits n) : g x → Generated g x
  | sum (x y : Bits n) : Generated g x → Generated g y → Generated g (add x y)

theorem subspaceAgree {n : Nat} {g : Bits n → Prop} (A B : Bits n → Bits n)
    (az : A z = z) (bz : B z = z)
    (aa : ∀ x y, A (add x y) = add (A x) (A y))
    (ba : ∀ x y, B (add x y) = add (B x) (B y))
    (base : ∀ x, g x → A x = B x) (v : Bits n) (hv : Generated g v) :
    A v = B v := by
  induction hv with
  | zero => rw [az, bz]
  | gen x hx => exact base x hx
  | sum x y _ _ ihx ihy => rw [aa, ba, ihx, ihy]

theorem pairedDifference {n : Nat} {a b c x y : Bits n}
    (h1 : add a c = x) (h2 : add b c = y) : add a b = add x y := by
  rw [← h1, ← h2]
  funext j
  change Bool.xor (a j) (b j) =
    Bool.xor (Bool.xor (a j) (c j)) (Bool.xor (b j) (c j))
  cases a j <;> cases b j <;> cases c j <;> decide

theorem affineImpossible {n : Nat} (A : Bits n → Bits n)
    (az : A z = z) (aa : ∀ x y, A (add x y) = add (A x) (A y))
    (S D : Nat → Bits n) (offset : Bits n)
    (obs : ∀ i, add (A (add (S i) (D i))) offset = S i)
    (ann : ∀ i, A (D i) = z)
    (span : ∀ x, Generated (fun w => ∃ i, w = add (S i) (S 0)) x)
    (nz : ∃ i, D i ≠ z) : False := by
  have hS (i : Nat) : add (A (S i)) offset = S i := by
    have h := obs i
    rw [aa, ann] at h
    have r (x : Bits n) : add x z = x := by
      funext j
      change Bool.xor (x j) false = x j
      cases x j <;> decide
    rw [r] at h
    exact h
  have diff (i : Nat) : A (add (S i) (S 0)) = add (S i) (S 0) := by
    rw [aa]
    exact pairedDifference (hS i) (hS 0)
  have eq (x : Bits n) : A x = x := by
    apply subspaceAgree A id az rfl aa (fun _ _ => rfl) ?_ x (span x)
    intro w hw
    obtain ⟨i, rfl⟩ := hw
    exact diff i
  obtain ⟨i, hi⟩ := nz
  exact hi ((eq (D i)).symm.trans (ann i))

theorem generatedSubst {n : Nat} {g h : Bits n → Prop}
    (s : ∀ x, g x → Generated h x) (x : Bits n) (hx : Generated g x) :
    Generated h x := by
  induction hx with
  | zero => exact Generated.zero
  | gen x hx => exact s x hx
  | sum x y _ _ ix iy => exact Generated.sum x y ix iy

theorem joinWitness {n : Nat} (g : Bits n → Prop) (a p x : Bits n) :
    Generated (fun v => g v ∨ v = a ∨ v = p) x ↔
    Generated (fun v => g v ∨ v = add a p ∨ v = p) x := by
  have h : add (add a p) p = a := by
    funext j
    change Bool.xor (Bool.xor (a j) (p j)) (p j) = a j
    cases a j <;> cases p j <;> decide
  constructor
  · intro hx
    apply generatedSubst ?_ x hx
    intro v hv
    rcases hv with g0 | hv | hv
    · exact Generated.gen v (Or.inl g0)
    · rw [hv]
      have hx : Generated (fun v => g v ∨ v = add a p ∨ v = p) (add (add a p) p) :=
        Generated.sum (add a p) p
          (Generated.gen _ (Or.inr (Or.inl rfl))) (Generated.gen _ (Or.inr (Or.inr rfl)))
      rw [h] at hx
      exact hx
    · rw [hv]
      exact Generated.gen _ (Or.inr (Or.inr rfl))
  · intro hx
    apply generatedSubst ?_ x hx
    intro v hv
    rcases hv with g0 | hv | hv
    · exact Generated.gen v (Or.inl g0)
    · rw [hv]
      exact Generated.sum a p
        (Generated.gen _ (Or.inr (Or.inl rfl))) (Generated.gen _ (Or.inr (Or.inr rfl)))
    · rw [hv]
      exact Generated.gen _ (Or.inr (Or.inr rfl))

#print axioms generatedSubst
#print axioms joinWitness
#print axioms subspaceAgree
#print axioms pairedDifference
#print axioms affineImpossible
end AffineReadout

