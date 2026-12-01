import Lean
set_option autoImplicit false
namespace HybridGuard

theorem mux_affine (b l h : Bool) :
    (if b then h else l) = (l != (b && (l != h))) := by
  cases b <;> cases l <;> cases h <;> decide

theorem one_sided_zero (g b p : Bool)
    (cert : g = true → b = true → p = false) :
    (g && p) = (g && !b && p) := by
  cases g <;> cases b <;> cases p <;> simp_all

theorem one_sided_affine (g b p l : Bool)
    (cert : g = true → b = false → p = l) :
    (g && p) = ((g && !b && l) != (g && b && p)) := by
  cases g <;> cases b <;> cases p <;> cases l <;> simp_all

theorem ccx_guard (g b a c t : Bool)
    (cert : g = true → b = true → (a && c) = false) :
    (t != (g && a && c)) = (t != (g && !b && a && c)) := by
  cases g <;> cases b <;> cases a <;> cases c <;> cases t <;> simp_all

theorem ccz_guard (g b a c d : Bool)
    (cert : g = true → b = true → (a && c) = false) :
    (g && a && c && d) = (g && !b && a && c && d) := by
  cases g <;> cases b <;> cases a <;> cases c <;> cases d <;> simp_all

#print axioms mux_affine
#print axioms one_sided_zero
#print axioms one_sided_affine
#print axioms ccx_guard
#print axioms ccz_guard
end HybridGuard
