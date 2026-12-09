import Lean
namespace ExteriorTriangleNorm

-- Algebraic proof over any characteristic-two quadratic space satisfying
-- these explicit laws. No assumption of free physical access to cached norms.
theorem basisTriangle {F V : Type}
    (addF mulF : F → F → F) (sq : F → F)
    (addV : V → V → V) (smul : F → V → V)
    (q : V → F) (polar : V → V → F)
    (hpolar : ∀ x y, q (addV x y) = addF (addF (q x) (q y)) (polar x y))
    (hscale : ∀ a x, q (smul a x) = mulF (sq a) (q x))
    (hbilin : ∀ a b x y, polar (smul a x) (smul b y) =
      mulF (mulF a b) (polar x y))
    (hcancel : ∀ x y z, addF (addF (addF x y) z) (addF x y) = z)
    (a b : F) (u v : V) :
    q (addV (smul a u) (smul b v)) =
      addF (addF (mulF (sq a) (q u)) (mulF (sq b) (q v)))
        (mulF (mulF a b) (addF (q (addV u v)) (addF (q u) (q v)))) := by
  have hrec : addF (q (addV u v)) (addF (q u) (q v)) = polar u v := by
    rw [hpolar]
    exact hcancel (q u) (q v) (polar u v)
  calc
    q (addV (smul a u) (smul b v)) =
        addF (addF (q (smul a u)) (q (smul b v)))
          (polar (smul a u) (smul b v)) := hpolar _ _
    _ = _ := by simp only [hscale, hbilin, hrec]

-- A shared line yields a relation between distinct exterior planes.
theorem sharedLine {F : Type} (add mul : F → F → F)
    (dist : ∀ x y z, mul x (add y z) = add (mul x y) (mul x z))
    (shuffle : ∀ a b c d, add (add a b) (add c d) = add (add a c) (add b d))
    (ri rj si sj ti tj : F) :
    add (mul ri (add sj tj)) (mul rj (add si ti)) =
      add (add (mul ri sj) (mul rj si)) (add (mul ri tj) (mul rj ti)) := by
  simp only [dist]
  exact shuffle _ _ _ _

-- X-basis measurement debt pulls back through an affine XOR accumulator.
theorem phasePullback (a b c mask : Bool) :
    (mask && Bool.xor (Bool.xor a b) c) =
      Bool.xor (Bool.xor (mask && a) (mask && b)) (mask && c) := by
  cases a <;> cases b <;> cases c <;> cases mask <;> decide

theorem xorRestore (dirty value : Bool) :
    Bool.xor (Bool.xor dirty value) value = dirty := by
  cases dirty <;> cases value <;> decide

#print axioms basisTriangle
#print axioms sharedLine
#print axioms phasePullback
#print axioms xorRestore
end ExteriorTriangleNorm
