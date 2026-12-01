import Std
namespace Q36c
theorem ccx_echo (a b t c g : Bool) :
  (g && (a && b && c)) =
    ((g && (t && c)) ^^ (g && ((t ^^ (a && b)) && c))) := by
  cases a <;> cases b <;> cases t <;> cases c <;> cases g <;> decide
theorem guarded_transport (p q c d : Bool) (hp : p = q) (hc : c = d) :
  (p && c) = (q && d) := by simp [hp,hc]
theorem affine_support (a b c : Bool) (h : c = (a ^^ b)) :
  (a && b && c) = false := by
  subst c
  cases a <;> cases b <;> decide
end Q36c
