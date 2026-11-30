import Std
namespace WeightedDeferred

theorem weighted_split {F : Type} (add mul : F → F → F) (zero one : F)
    (ha : ∀ a b c, add (add a b) c = add a (add b c))
    (hc : ∀ a b, add a b = add b a)
    (hz : ∀ a, add a zero = a)
    (hx : ∀ a, add a a = zero)
    (hm : ∀ a b c, mul (mul a b) c = mul a (mul b c))
    (hmc : ∀ a b, mul a b = mul b a)
    (h1 : ∀ a, mul a one = a)
    (hd : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c))
    (x y wx wy ib : F) (hi : mul (add x y) ib = one) :
    mul (add (mul wx y) (mul wy x)) ib =
      add wx (mul (add wx wy) (mul x ib)) := by
  have hs : add (mul x ib) (mul y ib) = one := by
    rw [← hd]
    exact hi
  have hy : mul y ib = add one (mul x ib) := by
    calc
      mul y ib = add (mul y ib) zero := (hz _).symm
      _ = add (mul y ib) (add (mul x ib) (mul x ib)) := by rw [hx]
      _ = add (add (mul y ib) (mul x ib)) (mul x ib) := (ha _ _ _).symm
      _ = add one (mul x ib) := by rw [hc (mul y ib) (mul x ib), hs]
  have hdl : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c) := by
    intro a b c
    rw [hmc a (add b c), hd, hmc b a, hmc c a]
  calc
    mul (add (mul wx y) (mul wy x)) ib =
      add (mul (mul wx y) ib) (mul (mul wy x) ib) := hd _ _ _
    _ = add (mul wx (mul y ib)) (mul wy (mul x ib)) := by rw [hm, hm]
    _ = add (add wx (mul wx (mul x ib))) (mul wy (mul x ib)) := by
      rw [hy, hdl, h1]
    _ = add wx (mul (add wx wy) (mul x ib)) := by rw [ha, ← hd]

theorem recover_weight {F : Type} (add : F → F → F) (zero : F)
    (ha : ∀ a b c, add (add a b) c = add a (add b c))
    (hz : ∀ a, add a zero = a)
    (hx : ∀ a, add a a = zero)
    (w t : F) : add (add w t) t = w := by rw [ha, hx, hz]

theorem cnot_dual (a b u v : Bool) :
    ((a && u) ^^ ((b ^^ a) && v)) = ((a && (u ^^ v)) ^^ (b && v)) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

theorem adjoint_composition {A B C X Y Z : Type}
    (dotA : A → X → Bool) (dotB : B → Y → Bool) (dotC : C → Z → Bool)
    (f : A → B) (g : B → C) (ft : Y → X) (gt : Z → Y)
    (hf : ∀ a y, dotB (f a) y = dotA a (ft y))
    (hg : ∀ b z, dotC (g b) z = dotB b (gt z))
    (a : A) (z : Z) :
    dotC (g (f a)) z = dotA a (ft (gt z)) := by
  rw [hg, hf]

theorem resource_receipt :
    41551 - 37913 = 3638 ∧
    11453 + 26460 = 37913 ∧
    3247 + 31419 + 3247 = 37913 ∧
    840 + 55 = 895 ∧
    55 + 5 = 60 ∧
    34 * 878 + 870 + 17 * 41 = 31419 := by decide

theorem measured_seam_budget :
    4025 * 11 = 44275 ∧
    316000 * 512 + 22619135 - 161837211 - 30730 * 512 = 6840164 ∧
    316000 * 512 + 22619135 - 161845438 - 30730 * 512 = 6831937 ∧
    316000 * 512 + 22619135 - 161837211 - 37913 * 512 = 3162468 ∧
    316000 * 512 + 22619135 - 161845438 - 37913 * 512 = 3154241 := by decide

#print axioms weighted_split
#print axioms recover_weight
#print axioms cnot_dual
#print axioms adjoint_composition
#print axioms resource_receipt
#print axioms measured_seam_budget
end WeightedDeferred
