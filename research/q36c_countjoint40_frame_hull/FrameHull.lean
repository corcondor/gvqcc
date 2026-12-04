import Std
set_option autoImplicit false
namespace FrameHull
def shear {S : Type} (p : S → Bool) (d : S → S) (x : S) : S :=
  if p x then d x else x

theorem commute {S : Type} (p q : S → Bool) (d e : S → S)
    (hp : ∀ x, p (e x) = p x) (hq : ∀ x, q (d x) = q x)
    (hd : ∀ x, d (e x) = e (d x)) (x : S) :
    shear p d (shear q e x) = shear q e (shear p d x) := by
  cases hq0 : q x <;> cases hp0 : p x <;>
    simp [shear, hq0, hp0, hp, hq, hd]

theorem conjugate {A B : Type} (f : A → B) (g : B → A)
    (h : ∀ a, g (f a) = a) (p : A → Bool) (d : A → A) (a : A) :
    shear (fun y => p (g y)) (fun y => f (d (g y))) (f a) = f (shear p d a) := by
  cases ha : p a <;> simp [shear, h, ha]

def x (a b : Bool) : Bool := Bool.xor a b
def s (a b : Bool) : Bool := a && b
theorem phase_pullback (phase m u v : Bool) :
    x phase (s m (x u v)) = x (x phase (s m u)) (s m v) := by
  cases phase <;> cases m <;> cases u <;> cases v <;> decide

-- Individual coordinate-pair expansion of the GF(4) quadratic form.
theorem gf4_coeff (a b c d : Bool) :
    (x (s a c) (s b d),
      x (x (s a d) (s b c)) (s b d)) =
    (x (s a c) (s b d), x (s (x a b) (x c d)) (s a c)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

-- GF(8) with w^3 = w + 1; coefficient expansion using binary evaluations.
theorem gf8_coeff (a b c d e f : Bool) :
    (x (x (s a d) (s b f)) (s c e),
     x (x (x (x (s a e) (s b d)) (s b f)) (s c e)) (s c f),
     x (x (x (s a f) (s c d)) (s b e)) (s c f)) =
    (x (x (x (s a d) (s (x b c) (x e f))) (s b e)) (s c f),
     x (x (s (x a b) (x d e)) (s a d)) (s (x b c) (x e f)),
     x (x (s b e) (s (x a c) (x d f))) (s a d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases f <;> decide
theorem region_saving : (411599 - 168711 : Nat) = 242888 := by decide
theorem full_saving : (498972557 - 498729669 : Nat) = 242888 := by decide
theorem budget : (498729669 : Nat) < 499000000 := by decide
#print axioms commute
#print axioms conjugate
#print axioms phase_pullback
#print axioms gf4_coeff
#print axioms gf8_coeff
#print axioms region_saving
#print axioms full_saving
#print axioms budget
end FrameHull
