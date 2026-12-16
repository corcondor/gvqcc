import Std

namespace V5Implementation

def bx (a b : Bool) : Bool := Bool.xor a b

theorem xor_undo (a b : Bool) : bx (bx a b) b = a := by
  cases a <;> cases b <;> decide

-- Bit order is least significant first, as in WORD+12*i+k.
-- encode: CX(k+1,k) for increasing k. decode: decreasing k.
def grayEncode : List Bool → List Bool
  | [] => []
  | a :: xs => bx a (xs.headD false) :: grayEncode xs

def grayDecode : List Bool → List Bool
  | [] => []
  | g :: gs =>
      let xs := grayDecode gs
      bx g (xs.headD false) :: xs

theorem gray_decode_encode (xs : List Bool) :
    grayDecode (grayEncode xs) = xs := by
  induction xs with
  | nil => rfl
  | cons a xs ih =>
    simp only [grayEncode, grayDecode, ih, xor_undo]

theorem gray_injective {x y : List Bool} (h : grayEncode x = grayEncode y) :
    x = y := by
  have h' := congrArg grayDecode h
  simpa only [gray_decode_encode] using h'

theorem gray_equal (x y : List Bool) :
    (grayEncode x = grayEncode y) ↔ x = y := by
  exact ⟨gray_injective, congrArg grayEncode⟩

theorem gray_zero12 :
    grayEncode (List.replicate 12 false) = List.replicate 12 false := by
  decide

theorem gray_zero_test (x : List Bool) :
    (grayEncode x = List.replicate 12 false) ↔ x = List.replicate 12 false := by
  constructor
  · intro h
    exact gray_injective (h.trans gray_zero12.symm)
  · intro h
    simpa only [h] using gray_zero12

-- Run lengths, equal-word tests, zero tests, count comparisons and payload
-- movement in the original selector are unchanged. This lemma proves the
-- deferred payload decoding step for any selected subsequence.
def selectRows : List Bool → List (List Bool) → List (List Bool)
  | [], _ => []
  | _ :: _, [] => []
  | k :: ks, x :: xs =>
    if k then x :: selectRows ks xs else selectRows ks xs

theorem deferred_select (flags : List Bool) (rows : List (List Bool)) :
    (selectRows flags (rows.map grayEncode)).map grayDecode =
      selectRows flags rows := by
  induction flags generalizing rows with
  | nil => rfl
  | cons k ks ih =>
    cases rows with
    | nil => rfl
    | cons x xs =>
      cases k <;> simp [selectRows, ih, gray_decode_encode]

theorem deferred_choice (c : Bool) (x y : List Bool) :
    grayDecode (if c then grayEncode x else grayEncode y) =
      (if c then x else y) := by
  cases c <;> simp [gray_decode_encode]

-- Actual Boolean gate action. HMR's phase is represented by a sign bit.
def ccx (a b t : Bool) : Bool := bx t (a && b)

theorem ccx_inverse (a b t : Bool) :
    ccx a b (ccx a b t) = t := by
  cases a <;> cases b <;> cases t <;> decide

theorem hmr_repayment (a b m : Bool) :
    bx (m && ccx a b false) (m && a && b) = false := by
  cases a <;> cases b <;> cases m <;> decide

-- Dirty-output frame for projected product scatter. CX(x,y), add p to x,
-- CX(x,y) adds p to both outputs without assuming either is zero.
theorem dirty_scatter (x y p : Bool) :
    bx (bx y x) (bx x p) = bx y p := by
  cases x <;> cases y <;> cases p <;> decide

structure Roots where
  r0 : Bool
  r1 : Bool
  r2 : Bool
  r3 : Bool
  r4 : Bool
  r5 : Bool
  s : Bool
  deriving DecidableEq

-- Exact sequence from detector637/compact_build.py make_phase:
-- CCX(1,2,s), X(1), X(2), CCX(3,4,1), CCX(1,5,2).
def prepare (r : Roots) : Roots :=
  let s := ccx r.r1 r.r2 r.s
  let a := !r.r1
  let b := !r.r2
  let a := ccx r.r3 r.r4 a
  let b := ccx a r.r5 b
  { r with r1 := a, r2 := b, s := s }

def unprepare (r : Roots) : Roots :=
  let b := ccx r.r1 r.r5 r.r2
  let a := ccx r.r3 r.r4 r.r1
  let b := !b
  let a := !a
  let s := ccx a b r.s
  { r with r1 := a, r2 := b, s := s }

def terminalPhase (r : Roots) : Bool :=
  let p := prepare r
  p.r0 && p.s && p.r2

def terminalRestore (r : Roots) : Roots := unprepare (prepare r)

theorem terminal_restore_all (a b c d e f s : Bool) :
    terminalRestore ⟨a,b,c,d,e,f,s⟩ = ⟨a,b,c,d,e,f,s⟩ := by
  cases a <;> cases b <;> cases c <;> cases d <;>
    cases e <;> cases f <;> cases s <;> decide

-- This is a conditional-clean theorem, not a proof of the entire residual
-- oracle. A true r0 implies s=false; other branches need no zero promise.
theorem terminal_phase_guarded (a b c d e f s : Bool) :
    ((a && s) || (terminalPhase ⟨a,b,c,d,e,f,s⟩ ==
      (a && b && c && d && e && f))) = true := by
  cases a <;> cases b <;> cases c <;> cases d <;>
    cases e <;> cases f <;> cases s <;> decide

theorem terminal_phase_clean (a b c d e f s : Bool)
    (h : a && s = false) :
    terminalPhase ⟨a,b,c,d,e,f,s⟩ = (a && b && c && d && e && f) := by
  cases a <;> cases b <;> cases c <;> cases d <;>
    cases e <;> cases f <;> cases s <;> simp_all [terminalPhase, prepare, ccx, bx]

end V5Implementation

#print axioms V5Implementation.xor_undo
#print axioms V5Implementation.gray_decode_encode
#print axioms V5Implementation.gray_injective
#print axioms V5Implementation.gray_equal
#print axioms V5Implementation.gray_zero12
#print axioms V5Implementation.gray_zero_test
#print axioms V5Implementation.deferred_select
#print axioms V5Implementation.deferred_choice
#print axioms V5Implementation.ccx_inverse
#print axioms V5Implementation.hmr_repayment
#print axioms V5Implementation.dirty_scatter
#print axioms V5Implementation.terminal_restore_all
#print axioms V5Implementation.terminal_phase_guarded
#print axioms V5Implementation.terminal_phase_clean
