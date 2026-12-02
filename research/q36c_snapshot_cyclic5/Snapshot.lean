import Std
set_option autoImplicit false
namespace SnapshotCyclic
def x (a b : Bool) : Bool := Bool.xor a b
def mux (t g c : Bool) : Bool := if g then c else t
theorem scoped_assign (t g c : Bool) :
    x (if g then false else x t c) c = mux t g c := by
  cases t <;> cases g <;> cases c <;> decide
theorem scoped_assign_outer (e t g c : Bool) :
    (if e then x (if g then false else x t c) c else t) =
    (if Bool.and e g then c else t) := by
  cases e <;> cases t <;> cases g <;> cases c <;> decide
theorem single_scope (e g t c : Bool) :
    (if e then if g then c else t else t) =
    (if Bool.and e g then c else t) := by
  cases e <;> cases g <;> cases t <;> cases c <;> decide
theorem restore_live {I : Type} (live : I → Bool) (s t : I → Bool)
    (h : ∀ i, live i = true → s i = t i) (i : I) (hi : live i = true) :
    s i = t i := h i hi
theorem guarded_read_agree (g h t u c d : Bool)
    (hg : g = h) (ht : t = u) (hc : c = d) :
    mux t g c = mux u h d := by
  subst h; subst u; subst d; rfl
theorem phase_swap (a b u v : Bool) :
    x (Bool.and a u) (Bool.and b v) =
    x (Bool.and b v) (Bool.and a u) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide
theorem min_step (a b : Nat) : min a b ≤ a := Nat.min_le_left a b
theorem counts : (7626016 + 2 * 225320 : Nat) = 8076656 := by decide
theorem prefix_size : (82263081 - 8076656 : Nat) = 74186425 := by decide
theorem instruction_budget : (437507046 : Nat) < 499000000 := by decide
theorem paired_gain : (161850580 - 161850162 : Nat) = 418 := by decide
#print axioms scoped_assign
#print axioms scoped_assign_outer
#print axioms single_scope
#print axioms restore_live
#print axioms guarded_read_agree
#print axioms phase_swap
#print axioms min_step
#print axioms counts
#print axioms prefix_size
#print axioms instruction_budget
#print axioms paired_gain
end SnapshotCyclic
