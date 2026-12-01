import Std
set_option autoImplicit false
namespace Q36cCoherentProduct
def x (a b : Bool) : Bool := Bool.xor a b
theorem dirty_cache (g v p : Bool) :
    x (x v (g && p)) v = (g && p) := by
  cases g <;> cases v <;> cases p <;> decide
theorem data_reuse (t v p l : Bool) :
    x (x (x t (x v p)) v) l = x t (x p l) := by
  cases t <;> cases v <;> cases p <;> cases l <;> decide
theorem phase_reuse (z v p l : Bool) :
    x (x ((x v p) && z) (v && z)) (l && z) = ((x p l) && z) := by
  cases z <;> cases v <;> cases p <;> cases l <;> decide
theorem parked_clear (t p l : Bool) :
    x (x (x p (x t (x p l))) t) l = false := by
  cases t <;> cases p <;> cases l <;> decide
theorem split_guard (g h t v p l : Bool) :
    x (x t (h && g && x (x (x v p) v) l))
      (h && !g && x p l) = x t (h && x p l) := by
  cases g <;> cases h <;> cases t <;> cases v <;> cases p <;> cases l <;> decide
theorem affine_chart (a b : Bool) :
    (a && x a b) = x (a && b) a := by cases a <;> cases b <;> decide
#print axioms dirty_cache
#print axioms data_reuse
#print axioms phase_reuse
#print axioms parked_clear
#print axioms split_guard
#print axioms affine_chart
end Q36cCoherentProduct
