import Lean
set_option warningAsError true

-- A reversible in-place carry frame (local Boolean identity only).
def frame (a d c : Bool) : Bool × Bool × Bool :=
  let u := Bool.xor a c
  let v := Bool.xor a d
  (u, v, Bool.xor c (u && v))

def unframe (u v f : Bool) : Bool × Bool × Bool :=
  let c := Bool.xor f (u && v)
  let a := Bool.xor u c
  (a, Bool.xor v a, c)

theorem carryFrameRoundtrip (a d c : Bool) :
    unframe (frame a d c).1 (frame a d c).2.1 (frame a d c).2.2 = (a,d,c) := by
  cases a <;> cases d <;> cases c <;> decide

theorem carryPhase (a d c m : Bool) :
    (m && Bool.xor c ((Bool.xor a c) && (Bool.xor a d))) =
    Bool.xor (m && c) (m && (Bool.xor a c) && (Bool.xor a d)) := by
  cases a <;> cases d <;> cases c <;> cases m <;> decide

#print axioms carryFrameRoundtrip
#print axioms carryPhase
