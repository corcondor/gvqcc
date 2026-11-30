import Std
namespace PolarShear

def wedge (a b u v : Bool) : Bool := (a && v) ^^ (b && u)

-- A quadratic product is represented modulo affine terms.
theorem product_polar (a b u v : Bool) :
    (((a ^^ u) && (b ^^ v)) ^^ (a && b) ^^ (u && v)) =
      wedge a b u v := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

theorem plane_basis (a b : Bool) :
    (a && (a ^^ b)) = ((a && b) ^^ a) := by
  cases a <;> cases b <;> decide

theorem split_product (a b p : Bool) :
    ((a && (b ^^ p)) ^^ (a && p)) = (a && b) := by
  cases a <;> cases b <;> cases p <;> decide

theorem flip_common_factor (p a w c d : Bool) :
    ((p && a && c) ^^ (p && w && d)) =
      ((p && (a ^^ w) && c) ^^ (p && w && (c ^^ d))) := by
  cases p <;> cases a <;> cases w <;> cases c <;> cases d <;> decide

theorem flip_common_output (a b d e c : Bool) :
    ((a && b && c) ^^ (d && e && c)) =
      (((a ^^ d) && b && c) ^^ (d && (b ^^ e) && c)) := by
  cases a <;> cases b <;> cases d <;> cases e <;> cases c <;> decide

theorem plus_bridge (a b p w c d : Bool) :
    ((a && b && c) ^^ (p && w && d)) =
      ((a && (b ^^ p) && c) ^^ (p && w && (c ^^ d)) ^^
        (p && (a ^^ w) && c)) := by
  cases a <;> cases b <;> cases p <;> cases w <;> cases c <;> cases d <;> decide

theorem merge_same_plane (a b c d : Bool) :
    ((a && b && c) ^^ (a && b && d)) = (a && b && (c ^^ d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem merge_same_output (a b d c : Bool) :
    ((a && b && c) ^^ (a && d && c)) = (a && (b ^^ d) && c) := by
  cases a <;> cases b <;> cases d <;> cases c <;> decide

theorem stable_control (a v f : Bool) (h : v = false) :
    (a ^^ (v && f)) = a := by
  subst v
  cases a <;> cases f <;> decide

theorem stable_shear_commute (x c d p q : Bool) :
    ((x ^^ (c && p)) ^^ (d && q)) =
      ((x ^^ (d && q)) ^^ (c && p)) := by
  cases x <;> cases c <;> cases d <;> cases p <;> cases q <;> decide

theorem shear_involution (x c p : Bool) :
    ((x ^^ (c && p)) ^^ (c && p)) = x := by
  cases x <;> cases c <;> cases p <;> decide

theorem affine_debt (x a b : Bool) :
    ((x ^^ a) ^^ (a ^^ b)) = (x ^^ b) := by
  cases x <;> cases a <;> cases b <;> decide

theorem equal_seam (s t : Bool) (h : s = t) (phase : Bool → Bool) :
    phase s = phase t := by rw [h]

theorem guarded_union_paid (g h : Bool) :
    ((if g then 1 else 0) + (if h then 1 else 0) : Nat) =
      (if g || h then 1 else 0) + (if g && h then 1 else 0) := by
  cases g <;> cases h <;> decide

#print axioms product_polar
#print axioms plane_basis
#print axioms split_product
#print axioms flip_common_factor
#print axioms flip_common_output
#print axioms plus_bridge
#print axioms merge_same_plane
#print axioms merge_same_output
#print axioms stable_control
#print axioms stable_shear_commute
#print axioms shear_involution
#print axioms affine_debt
#print axioms equal_seam
#print axioms guarded_union_paid
end PolarShear
