import Lean
set_option autoImplicit false
set_option maxHeartbeats 0
namespace ContinuantCancel

-- Independent update functions commute and inverse pairs cancel.
theorem cancel_sandwich {S : Type} (f g h : S → S)
    (inv : ∀ x, g (f x) = x)
    (comm : ∀ x, h (f x) = f (h x)) :
    ∀ x, g (h (f x)) = h x := by
  intro x
  rw [comm x, inv]

def put {A : Type} (s : Nat → A) (i : Nat) (x : A) : Nat → A :=
  fun j => if j = i then x else s j

theorem other_coordinate {A : Type} (s : Nat → A) (i j : Nat) (x : A)
    (h : j ≠ i) : put s i x j = s j := by
  simp [put, h]

theorem same_coordinate {A : Type} (s : Nat → A) (i : Nat) (x : A) :
    put s i x i = x := by simp [put]

theorem independent_puts {A : Type} (s : Nat → A) (i j : Nat) (x y : A)
    (h : i ≠ j) : put (put s i x) j y = put (put s j y) i x := by
  funext k
  by_cases hi : k = i
  · subst k
    simp [put, h]
  · by_cases hj : k = j
    · subst k
      simp [put, hi]
    · simp [put, hi, hj]

def disjoint (a b : List Nat) : Bool := a.all (fun i => !(b.contains i))
def safe (r w cr cw : List Nat) : Bool :=
  disjoint w (cr ++ cw) && disjoint cw (r ++ w)
def cross1 : List Nat := [35] ++ (List.range 32).map (fun n => n+37)
def cross2 : List Nat := (List.range 16).map (fun n => 37+2*n)

theorem crossing_431_473 : safe [1,36] [36] (1::cross1) cross1 = true := by decide
theorem crossing_456_474 : safe [1,35] [35] (1::cross2) cross2 = true := by decide
theorem remaining_adjacent : [844,843,842,841].length = 4 := by decide
theorem removed_macros : (1236 : Nat) - 2*6 = 1224 := by decide
-- Four scale pairs, one multiply-add pair, one 17-product convolution pair.
theorem stage_paid : (4*2+1*2+17*2 : Nat)*42 = 1848 := by decide
theorem stage_cost : (80648 : Nat)-1848=78800 := by decide
theorem whole_gain : (1848 : Nat)*2=3696 := by decide
theorem profile34 : (227537 : Nat)-3696=223841 := by decide
theorem profile33 : (231921 : Nat)-3696=228225 := by decide
theorem profile30 : (247149 : Nat)-3696=243453 := by decide
theorem profile26 : (278193 : Nat)-3696=274497 := by decide
#print axioms cancel_sandwich
#print axioms independent_puts
#print axioms crossing_431_473
#print axioms crossing_456_474
#print axioms stage_paid
#print axioms whole_gain
#print axioms profile34
#print axioms profile33
#print axioms profile30
#print axioms profile26
end ContinuantCancel
