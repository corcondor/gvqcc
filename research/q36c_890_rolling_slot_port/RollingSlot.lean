import Std
set_option autoImplicit false
namespace RollingSlotPort
def bx (x y : Bool) : Bool := Bool.xor x y

-- Operations at different evaluation points commute when the old
-- evaluation controls are preserved. This is the local scheduling law.
def first {S T : Type} (f : S → S) (z : S × T) : S × T := (f z.1, z.2)
def second {S T : Type} (g : T → T) (z : S × T) : S × T := (z.1, g z.2)
theorem disjoint_points {S T : Type} (f : S → S) (g : T → T) (z : S × T) :
    first f (second g z) = second g (first f z) := rfl

theorem two_shears (a b w v p q : Bool) :
    let r := bx (a && p) (w && q)
    let s := bx (b && r) (v && p)
    s = bx (bx (a && b) v && p) (b && w && q) := by
  cases a <;> cases b <;> cases w <;> cases v <;> cases p <;> cases q <;> decide

-- A classical HMR mask is transported by the transpose of a linear shear.
theorem hmr_transpose (a b m n : Bool) :
    bx (a && m) (bx a b && n) = bx (a && bx m n) (b && n) := by
  cases a <;> cases b <;> cases m <;> cases n <;> decide

-- Allocations are delayed until a 12-bit word has been retired.
-- The verified physical schedule allows early = 12 or early = 0.
def clean (early : Nat) : List Nat :=
    if early == 12 then [47,23,35,23,35,23,47]
    else [47,23,47,35,23,47]
theorem early_clean : (clean 12).all (fun n => n ≥ 23) = true := by decide
theorem late_clean : (clean 0).all (fun n => n ≥ 23) = true := by decide
theorem five_pairs : ([12,0,0,0,0].flatMap clean).all (fun n => n ≥ 23) = true := by decide
theorem counts : 853+24=877 ∧ 853+36=889 ∧ 900-877=23 ∧
    900-889=11 ∧ 295*42=12390 ∧ 437200626-403518+441060=437238168 := by decide
#print axioms disjoint_points
#print axioms two_shears
#print axioms hmr_transpose
#print axioms early_clean
#print axioms late_clean
#print axioms five_pairs
#print axioms counts
end RollingSlotPort
