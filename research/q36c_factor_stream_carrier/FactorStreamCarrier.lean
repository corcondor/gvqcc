import Std
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace FactorStreamCarrier

-- Local ring identities, with the required axioms as explicit hypotheses.
theorem strip {R : Type} (add mul : R → R → R)
    (dist : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c))
    (assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c))
    (comm : ∀ a b : R, mul a b = mul b a)
    (w a f h : R) :
    mul w (add (mul a f) h) = add (mul a (mul w f)) (mul w h) := by
  rw [dist]
  have eq : mul w (mul a f) = mul a (mul w f) := by
    rw [← assoc, comm w a, assoc]
  rw [eq]

theorem undo_singular {R : Type} (add mul : R → R → R)
    (cancel : ∀ x y : R, add (add x y) x = y)
    (a f h : R) :
    add (add (mul a f) h) (mul a f) = h := cancel _ _

theorem undo_regular {R : Type} (add mul : R → R → R)
    (cancel : ∀ x y : R, add (add x y) x = y)
    (a f w h : R) :
    add (add (mul a f) (mul w h)) (mul a f) = mul w h := cancel _ _

theorem capacity (j s : Nat) (hj : j ≤ 10) (_hs : 2*s ≤ j) :
    12*(2*j+1-2*s)+j+24*(10-j) ≤ 262 := by omega

theorem physical_capacity : 613+262+24 = 899 ∧ 262+24 ≤ 287 := by decide

-- Exact GF(4096) computations in the pinned field representation.
def gfLoop : Nat → Nat → Nat → Nat
  | 0,_,_ => 0
  | n+1,a,b =>
    Nat.xor (if b % 2 = 1 then a else 0)
      (gfLoop n (Nat.xor (a*2) (if a.testBit 11 then 4179 else 0)) (b/2))
def gf (a b : Nat) := gfLoop 12 a b
def tr (a : Nat) : Nat :=
  ((List.range 12).foldl (fun (v : Nat × Nat) _ =>
    (gf v.1 v.1, Nat.xor v.2 v.1)) (a,0)).2

def weights : List (Nat × Nat × Nat × Nat) :=
  [(1421,632,2623,3020),(3536,1997,183,3816),
   (1463,1235,183,3816),(3772,3676,12,3034),
   (1971,1010,12,3034),(2974,1404,3871,3838),
   (3350,2036,3871,3838),(334,3303,2713,2277),
   (2819,792,2713,2277),(3406,1058,2412,3521)]
theorem weight_trace_certificate :
    weights.all (fun v => gf v.1 v.2.2.1 == v.2.1 &&
      gf v.2.2.1 v.2.2.2 == 1 &&
      tr (gf v.2.2.2 v.2.2.2) == 1) = true := by decide

def action (a : List Nat) (p q : Nat) : Nat × Nat :=
  (a.zip (weights.map (·.1))).foldl
    (fun z aw => (Nat.xor (gf aw.1 z.1) (gf aw.2 z.2),z.1)) (p,q)
def zeroA : List Nat := List.replicate 10 0
def altA : List Nat := [0,1,0,0,0,0,0,0,0,0]

-- At x=0, both transfers agree on the first standard basis vector,
-- but their actions on the second standard basis vector disagree.
theorem first_column_collision_at_zero :
    action zeroA 1 0 = action altA 1 0 ∧
    action zeroA 0 1 ≠ action altA 0 1 := by decide

#print axioms strip
#print axioms undo_singular
#print axioms undo_regular
#print axioms capacity
#print axioms physical_capacity
#print axioms weight_trace_certificate
#print axioms first_column_collision_at_zero
end FactorStreamCarrier
