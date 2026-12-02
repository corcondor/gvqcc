import Std
set_option autoImplicit false
namespace PhaseFusion
def repay (p v m : Bool) : Bool := Bool.xor (Bool.xor p (v && m)) (v && m)
theorem repay_cancel (p v m : Bool) : repay p v m = p := by
  cases p <;> cases v <;> cases m <;> decide

def oldPhase (a b c d e f g h i j k l z m0 m1 m2 m3 m4 m5 m6 m7 m8 m9 : Bool) : Bool :=
  let p0 := a && b
  let p1 := p0 && c
  let p2 := p1 && d
  let p3 := p2 && e
  let p4 := p3 && f
  let p5 := p4 && g
  let p6 := p5 && h
  let p7 := p6 && i
  let p8 := p7 && j
  let p9 := p8 && k
  let phase := (p9 && l) && z
  let r0 := repay phase p9 m0
  let r1 := repay r0 p8 m1
  let r2 := repay r1 p7 m2
  let r3 := repay r2 p6 m3
  let r4 := repay r3 p5 m4
  let r5 := repay r4 p4 m5
  let r6 := repay r5 p3 m6
  let r7 := repay r6 p2 m7
  let r8 := repay r7 p1 m8
  let r9 := repay r8 p0 m9
  r9

def newPhase (a b c d e f g h i j k l z m0 m1 m2 m3 m4 m5 m6 m7 m8 m9 : Bool) : Bool :=
  let p0 := a && b
  let p1 := c && d
  let p2 := e && f
  let p3 := g && h
  let p4 := i && j
  let p5 := k && l
  let p6 := p0 && p1
  let p7 := p2 && p3
  let p8 := p4 && p5
  let p9 := p6 && p7
  let phase := (p9 && p8) && z
  let r0 := repay phase p9 m0
  let r1 := repay r0 p8 m1
  let r2 := repay r1 p7 m2
  let r3 := repay r2 p6 m3
  let r4 := repay r3 p5 m4
  let r5 := repay r4 p4 m5
  let r6 := repay r5 p3 m6
  let r7 := repay r6 p2 m7
  let r8 := repay r7 p1 m8
  let r9 := repay r8 p0 m9
  r9

-- Local phase law, 13 arbitrary input bits and ten arbitrary HMR coins.
theorem fusion (a b c d e f g h i j k l z m0 m1 m2 m3 m4 m5 m6 m7 m8 m9 : Bool) :
    oldPhase a b c d e f g h i j k l z m0 m1 m2 m3 m4 m5 m6 m7 m8 m9 = newPhase a b c d e f g h i j k l z m0 m1 m2 m3 m4 m5 m6 m7 m8 m9 := by
  simp only [oldPhase, newPhase, repay_cancel, Bool.and_assoc]

theorem transpose_shear (a b u v : Bool) :
    Bool.xor (u && Bool.xor a b) (v && b) =
      Bool.xor (u && a) (Bool.xor u v && b) := by
  cases a <;> cases b <;> cases u <;> cases v <;> decide

theorem dirty_echo (t a b c : Bool) :
    Bool.xor (t && c) (Bool.xor t (a && b) && c) = (a && b && c) := by
  cases t <;> cases a <;> cases b <;> cases c <;> decide

theorem plane_basis (a b : Bool) :
    (a && Bool.xor a b) = Bool.xor a (a && b) := by
  cases a <;> cases b <;> decide

#print axioms fusion
#print axioms transpose_shear
#print axioms dirty_echo
#print axioms plane_basis
end PhaseFusion
