import Std

namespace C44.GivensSigns

set_option maxRecDepth 8192
set_option maxHeartbeats 2000000

/-- Exact signed index of sin(pi*w/64) in the nonnegative first-quadrant
    sine table, with a unique zero representation. -/
def sineIndex (w : Nat) : Nat × Bool :=
  let t := w % 128
  let h := t % 64
  let m := if h ≤ 32 then h else 64-h
  (m, decide (64 ≤ t) && decide (m ≠ 0))

def cosineIndex (w : Nat) := sineIndex (w+32)

def signedIndex (s : Bool) (x : Nat × Bool) : Nat × Bool :=
  (x.1, if x.1 = 0 then false else Bool.xor s x.2)

/-- Incoming sign h; requested outgoing cosine sign u and sine sign v. -/
def remap (w : Nat) (h u v : Bool) : Nat :=
  (((if Bool.xor u v then 128-w%128 else w) % 128) +
      (if Bool.xor h u then 64 else 0)) % 128

/-- Simultaneous signed-index identity for both trigonometric outputs at
    every representable angle. -/
theorem all_words :
    ∀ (w : Fin 128) (h u v : Bool),
      signedIndex h (cosineIndex (remap w.val h u v)) =
        signedIndex u (cosineIndex w.val) ∧
      signedIndex h (sineIndex (remap w.val h u v)) =
        signedIndex v (sineIndex w.val) := by decide +kernel

/-- Reflection and half-turn give the exact XOR displacement used for
    fitting physical-output equivalence classes in the binary gate code. -/
theorem xor_displacement :
    ∀ (w : Fin 128) (h u v : Bool),
      (w.val ^^^ remap w.val h u v) =
        ((if Bool.xor u v then w.val ^^^ ((128-w.val)%128) else 0) ^^^
         (if Bool.xor h u then 64 else 0)) := by decide +kernel

end C44.GivensSigns

#print axioms C44.GivensSigns.all_words
#print axioms C44.GivensSigns.xor_displacement
