import Std
namespace AdjointDAG

def add (x y : Bool) : Bool := Bool.xor x y

theorem hmrDebt (m x d a b : Bool) :
    (m && add x (d && a && b)) =
      add (m && x) (m && d && a && b) := by
  cases m <;> cases x <;> cases d <;> cases a <;> cases b <;> decide

theorem controlledCX (g x d y e p : Bool) :
    add (add y (e && p)) (g && add x (d && p)) =
      add (add y (g && x)) ((add e (g && d)) && p) := by
  cases g <;> cases x <;> cases d <;> cases y <;> cases e <;> cases p <;> decide

theorem coefficientPool (m n a b : Bool) :
    add (m && a && b) (n && a && b) =
      (add m n && a && b) := by
  cases m <;> cases n <;> cases a <;> cases b <;> decide

theorem disjointDelta (u v x p q : Bool) :
    add (add x (u && p)) (v && q) =
      add (add x (v && q)) (u && p) := by
  cases u <;> cases v <;> cases x <;> cases p <;> cases q <;> decide

theorem dirtyControlCancellation (x p : Bool) :
    add (add x p) p = x := by
  cases x <;> cases p <;> decide

theorem cxDual (a b x y g : Bool) :
    add (a && x) (b && add y (g && x)) =
      add ((add a (b && g)) && x) (b && y) := by
  cases a <;> cases b <;> cases x <;> cases y <;> cases g <;> decide

theorem offsetPhase (m a b c d : Bool) :
    (m && add a c && add b d) =
      add (add (m && a && b) (m && a && d))
        (add (m && c && b) (m && c && d)) := by
  cases m <;> cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem nonlinearGuard (g x y t d p : Bool) :
    add (add t (d && p)) (g && x && y) =
      add (add t (g && x && y)) (d && p) := by
  cases g <;> cases x <;> cases y <;> cases t <;> cases d <;> cases p <;> decide

#print axioms hmrDebt
#print axioms controlledCX
#print axioms coefficientPool
#print axioms disjointDelta
#print axioms dirtyControlCancellation
#print axioms cxDual
#print axioms offsetPhase
#print axioms nonlinearGuard
end AdjointDAG
