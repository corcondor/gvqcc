import Std
set_option autoImplicit false
namespace Union14SSA

def step (f d y : Bool) : Bool := Bool.xor (f && !d) y
theorem first_flag (d y : Bool) : step false d y = y := by
  cases d <;> cases y <;> decide

def write (g old new : Bool) : Bool := if g then new else old
theorem guard_true (x y : Bool) : write true x y = y := rfl
theorem guard_false (x y : Bool) : write false x y = x := rfl
theorem known_store (g x : Bool) : write g x x = x := by
  cases g <;> cases x <;> decide
theorem latched_scope (outer inner old new : Bool) :
    write outer old (write inner old new) = write (outer && inner) old new := by
  cases outer <;> cases inner <;> cases old <;> cases new <;> decide
theorem dead_write {I : Type} (s : I → Bool) (t : I → Bool) (target : I)
    (h : ∀ i, i ≠ target → s i = t i)
    (live : I → Bool) (hn : live target = false)
    (i : I) (hi : live i = true) : s i = t i := by
  apply h
  intro heq
  subst i
  rw [hn] at hi
  contradiction
theorem comparison_count : (953252 : Nat) * 14 = 13345528 := by decide
theorem core_delta : (68284705 - 67229493 : Nat) = 1055212 := by decide
theorem op_delta : (1018597807 - 1003824840 : Nat) = 14772967 := by decide
#print axioms first_flag
#print axioms guard_true
#print axioms guard_false
#print axioms known_store
#print axioms latched_scope
#print axioms dead_write
#print axioms comparison_count
#print axioms core_delta
#print axioms op_delta
end Union14SSA
