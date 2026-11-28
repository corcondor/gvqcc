import Std

namespace ReachableGuardPooling

def bval (b : Bool) : Nat := if b then 1 else 0

-- First extracted control order; the other five differ by permutation.
def g0 (a b c : Bool) : Bool := !a && b && c
def g1 (a b c : Bool) : Bool := a && !b && !c
def g2 (a b c : Bool) : Bool := a && b && !c
def g3 (a c : Bool) : Bool := !a && c
def g4 (a c : Bool) : Bool := !a && !c
def ninth (a b c : Bool) : Bool := (!a && !b) || (a && b && c)

def mask (a b c : Bool) : Nat :=
  bval (g0 a b c) + 130 * bval (g1 a b c) +
  68 * bval (g2 a b c) + 8 * bval (g3 a c) +
  48 * bval (g4 a c)

def activeEight (a b c : Bool) : Nat :=
  bval (g0 a b c) + 2 * bval (g1 a b c) +
  2 * bval (g2 a b c) + bval (g3 a c) +
  2 * bval (g4 a c)

theorem mask_range (a b c : Bool) :
    mask a b c = 0 ∨ mask a b c = 8 ∨ mask a b c = 9 ∨
    mask a b c = 48 ∨ mask a b c = 68 ∨ mask a b c = 130 := by
  cases a <;> cases b <;> cases c <;> decide

theorem two_slots (a b c : Bool) : activeEight a b c ≤ 2 := by
  cases a <;> cases b <;> cases c <;> decide

theorem three_slots (a b c : Bool) :
    activeEight a b c + bval (ninth a b c) ≤ 3 := by
  cases a <;> cases b <;> cases c <;> decide

theorem three_slots_attained :
    activeEight false false false + bval (ninth false false false) = 3 := by
  decide

theorem phase_mux (s p q : Bool) :
    Bool.xor (s && p) (!s && q) = (if s then p else q) := by
  cases s <;> cases p <;> cases q <;> decide

theorem cx_inverse (x y : Bool) : Bool.xor (Bool.xor x y) y = x := by
  cases x <;> cases y <;> decide

theorem onehot_disjoint (a b c x y z u v w : Bool)
    (h : (x,y,z) ≠ (u,v,w)) :
    ((a == x) && (b == y) && (c == z) &&
     (a == u) && (b == v) && (c == w)) = false := by
  cases a <;> cases b <;> cases c <;> cases x <;> cases y <;>
  cases z <;> cases u <;> cases v <;> cases w <;> simp_all

theorem incumbent_monotone (old new : Nat) :
    old ≤ (if old < new then new else old) := by
  split
  · exact Nat.le_of_lt ‹old < new›
  · exact Nat.le_refl old

#print axioms mask_range
#print axioms two_slots
#print axioms three_slots
#print axioms three_slots_attained
#print axioms phase_mux
#print axioms cx_inverse
#print axioms onehot_disjoint
#print axioms incumbent_monotone
end ReachableGuardPooling
