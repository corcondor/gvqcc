import Std
namespace OrbitTernaryShadow

def x (a b : Bool) : Bool := Bool.xor a b
def bval (b : Bool) : Nat := if b then 1 else 0
def g0 (a b c : Bool) : Bool := !a && b && c
def g1 (a b c : Bool) : Bool := a && !b && !c
def g2 (a b c : Bool) : Bool := a && b && !c
def g3 (a c : Bool) : Bool := !a && c
def g4 (a c : Bool) : Bool := !a && !c
def ninth (a b c : Bool) : Bool := (!a && !b) || (a && b && c)
def active (a b c : Bool) : Nat :=
    bval (g0 a b c) + 2*bval (g1 a b c) + 2*bval (g2 a b c) +
    bval (g3 a c) + 2*bval (g4 a c) + bval (ninth a b c)

theorem three_slots (a b c : Bool) : active a b c ≤ 3 := by
  cases a <;> cases b <;> cases c <;> decide

theorem three_slots_attained : active false false false = 3 := by decide

theorem phase_mux (s p q : Bool) :
    x (s && p) (!s && q) = (if s then p else q) := by
  cases s <;> cases p <;> cases q <;> decide

theorem xor_transport (a b c : Bool) :
    x (x a b) (x b c) = x a c := by
  cases a <;> cases b <;> cases c <;> decide

theorem conditional_shadow_hmr (enable coin q shadow phase tracked : Bool)
    (h : q = shadow) (hp : phase = tracked) :
    (if enable then false else q, x phase (enable && coin && q)) =
    (if enable then false else shadow, x tracked (enable && coin && shadow)) := by
  rw [h,hp]

theorem hmr_alias_snapshot (enable coin q phase : Bool) :
    x (x phase (enable && coin && q)) (enable && coin && q) = phase := by
  cases enable <;> cases coin <;> cases q <;> cases phase <;> decide

theorem sparse_chart_inverse (a b c : Bool) :
    x (x c (x a b)) (x a b) = c := by
  cases a <;> cases b <;> cases c <;> decide

theorem systematic_shear_inverse (u tr : Bool) :
    x (x u tr) tr = u := by
  cases u <;> cases tr <;> decide

theorem incumbent_monotone (old new : Nat) : old ≤ (if old < new then new else old) := by
  split
  · exact Nat.le_of_lt ‹old < new›
  · exact Nat.le_refl old

#print axioms three_slots
#print axioms three_slots_attained
#print axioms phase_mux
#print axioms xor_transport
#print axioms conditional_shadow_hmr
#print axioms hmr_alias_snapshot
#print axioms sparse_chart_inverse
#print axioms systematic_shear_inverse
#print axioms incumbent_monotone
end OrbitTernaryShadow
