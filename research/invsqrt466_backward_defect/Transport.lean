import Std
namespace BackwardDefect

-- Every law is pointwise for a fixed classical measurement history.
def diff (x y : Bool) : Bool := x ^^ y

theorem cx_transport (a t da dt g : Bool) :
    diff (t ^^ (g && a)) ((t ^^ dt) ^^ (g && (a ^^ da))) =
      (dt ^^ (g && da)) := by
  cases a <;> cases t <;> cases da <;> cases dt <;> cases g <;> decide

theorem product_difference (a b da db : Bool) :
    diff (a && b) ((a ^^ da) && (b ^^ db)) =
      ((a && db) ^^ (b && da) ^^ (da && db)) := by
  cases a <;> cases b <;> cases da <;> cases db <;> decide

theorem ccx_transport (a b t da db dt g : Bool) :
    diff (t ^^ (g && a && b))
      ((t ^^ dt) ^^ (g && (a ^^ da) && (b ^^ db))) =
      (dt ^^ (g && ((a && db) ^^ (b && da) ^^ (da && db)))) := by
  cases a <;> cases b <;> cases t <;> cases da <;> cases db <;> cases dt <;> cases g <;> decide

theorem ccx_involution (a b t g : Bool) :
    ((t ^^ (g && a && b)) ^^ (g && a && b)) = t := by
  cases a <;> cases b <;> cases t <;> cases g <;> decide

theorem fredkin_delta (s a b ds da db g : Bool) :
    diff (g && s && (a ^^ b))
      (g && (s ^^ ds) && ((a ^^ da) ^^ (b ^^ db))) =
    (g && ((s && (da ^^ db)) ^^ (ds && (a ^^ b)) ^^ (ds && (da ^^ db)))) := by
  cases s <;> cases a <;> cases b <;> cases ds <;> cases da <;> cases db <;> cases g <;> decide

theorem phase_debt (p f g d : Bool) :
    diff (p ^^ (g && f)) ((p ^^ d) ^^ (g && f)) = d := by
  cases p <;> cases f <;> cases g <;> cases d <;> decide

theorem hmr_reset_barrier (g x y : Bool) :
    (g && diff (x && !g) (y && !g)) = false := by
  cases g <;> cases x <;> cases y <;> decide

theorem hmr_phase_debt (m g x dx : Bool) :
    diff (m && g && x) (m && g && (x ^^ dx)) = (m && g && dx) := by
  cases m <;> cases g <;> cases x <;> cases dx <;> decide

theorem affine_injection (t p : Bool) : ((t ^^ p) ^^ p) = t := by
  cases t <;> cases p <;> decide

theorem guard_restricted (g x p : Bool) :
    diff x (x ^^ (g && p)) = (g && p) := by
  cases g <;> cases x <;> cases p <;> decide

#print axioms cx_transport
#print axioms product_difference
#print axioms ccx_transport
#print axioms ccx_involution
#print axioms fredkin_delta
#print axioms phase_debt
#print axioms hmr_reset_barrier
#print axioms hmr_phase_debt
#print axioms affine_injection
#print axioms guard_restricted
end BackwardDefect
