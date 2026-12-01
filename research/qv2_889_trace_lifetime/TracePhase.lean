import Std
set_option maxRecDepth 65536
set_option maxHeartbeats 0
namespace TracePhase
def full : Nat := 18446744073709551615
def f0 : Nat := 12297829382473034410
def f1 : Nat := 14757395258967641292
def f2 : Nat := 17361641481138401520
def f3 : Nat := 18374966859414961920
def f4 : Nat := 18446462603027742720
def f5 : Nat := 18446744069414584320
def f6 : Nat := (full ^^^ f2) &&& (f0 ^^^ f1)
def f7 : Nat := f6 &&& (full ^^^ f1)
def f8 : Nat := (full ^^^ f1 ^^^ f7) &&& (full ^^^ f0 ^^^ f6 ^^^ f7)
def f9 : Nat := (full ^^^ f5) &&& (full ^^^ f4)
def f10 : Nat := (full ^^^ f5 ^^^ f9) &&& (full ^^^ f3)
def f11 : Nat := (full ^^^ f4) &&& (full ^^^ f3 ^^^ f10)
def phaseWord : Nat := (full ^^^ f0 ^^^ f1 ^^^ f2 ^^^ f3 ^^^ f5 ^^^ f6 ^^^ f9 ^^^ f10 ^^^ (f0 &&& f4) ^^^ (f0 &&& f9) ^^^ (f0 &&& f11) ^^^ (f1 &&& f4) ^^^ (f1 &&& f5) ^^^ (f1 &&& f10) ^^^ (f2 &&& f4) ^^^ (f2 &&& f5) ^^^ (f2 &&& f9) ^^^ (f2 &&& f10) ^^^ (f2 &&& f11) ^^^ (f3 &&& f6) ^^^ (f3 &&& f7) ^^^ (f4 &&& f6) ^^^ (f4 &&& f7) ^^^ (f5 &&& f8) ^^^ (f6 &&& f9) ^^^ (f7 &&& f9) ^^^ (f7 &&& f11) ^^^ (f8 &&& f10))
def goal : Nat := 15289517209411335574
theorem six_product_phase : phaseWord = goal := by decide
def xtime (a : Nat) : Nat := if a.testBit 5 then (2*a) ^^^ 67 else 2*a
def mulAux : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | k+1, a, b => (if b % 2 == 1 then a else 0) ^^^ mulAux k (xtime a) (b/2)
def mul (a b : Nat) : Nat := mulAux 6 a b
def invs : List Nat := [0, 1, 33, 62, 49, 43, 31, 44, 57, 37, 52, 28, 46, 40, 22, 25, 61, 54, 51, 39, 26, 35, 14, 24, 23, 15, 20, 34, 11, 53, 45, 6, 63, 2, 27, 21, 56, 9, 50, 19, 13, 47, 48, 5, 7, 30, 12, 41, 42, 4, 38, 18, 10, 29, 17, 60, 36, 8, 59, 58, 55, 16, 3, 32]
def alphas : List Nat := [0, 33, 16, 49, 8, 41, 24, 57, 4, 37, 20, 53, 12, 45, 28, 61, 2, 35, 18, 51, 10, 43, 26, 59, 6, 39, 22, 55, 14, 47, 30, 63, 1, 32, 17, 48, 9, 40, 25, 56, 5, 36, 21, 52, 13, 44, 29, 60, 3, 34, 19, 50, 11, 42, 27, 58, 7, 38, 23, 54, 15, 46, 31, 62]
def inv (a : Nat) : Nat := invs.getD a 0
def alpha (m : Nat) : Nat := alphas.getD m 0
def tr (a : Nat) : Nat :=
  let b := mul a a
  let c := mul b b
  let d := mul c c
  let e := mul d d
  let f := mul e e
  a ^^^ b ^^^ c ^^^ d ^^^ e ^^^ f
def parity (a : Nat) : Bool := (List.range 6).foldl (fun p i => Bool.xor p (a.testBit i)) false
def cols : List Nat := [29, 5, 60, 7, 8, 58]
def toRows : List Nat := [48, 22, 5, 39, 24, 37]
def fromChart (x : Nat) : Nat := (List.range 6).foldl (fun a i => if x.testBit i then a ^^^ cols.getD i 0 else a) 0
def toChart (x : Nat) : Nat := (List.range 6).foldl (fun a i => if parity (x &&& toRows.getD i 0) then a + 2^i else a) 0
theorem inverse_check : (List.range 64).all (fun a => mul a (inv a) == (if a == 0 then 0 else 1)) = true := by decide
theorem chart_check : (List.range 64).all (fun a => toChart (fromChart a) == a) = true := by decide
theorem trace_check : (List.range 64).all (fun a => (if goal.testBit a then 1 else 0) == tr (inv (fromChart a))) = true := by decide
def maskCheck (m : Nat) : Bool := (List.range 64).all (fun n =>
  (if m == 0 then false else goal.testBit (toChart (mul n (inv (alpha m))))) == parity (m &&& inv n))
theorem masks_0_7 : ([0,1,2,3,4,5,6,7] : List Nat).all maskCheck = true := by decide
theorem masks_8_15 : ([8,9,10,11,12,13,14,15] : List Nat).all maskCheck = true := by decide
theorem masks_16_23 : ([16,17,18,19,20,21,22,23] : List Nat).all maskCheck = true := by decide
theorem masks_24_31 : ([24,25,26,27,28,29,30,31] : List Nat).all maskCheck = true := by decide
theorem masks_32_39 : ([32,33,34,35,36,37,38,39] : List Nat).all maskCheck = true := by decide
theorem masks_40_47 : ([40,41,42,43,44,45,46,47] : List Nat).all maskCheck = true := by decide
theorem masks_48_55 : ([48,49,50,51,52,53,54,55] : List Nat).all maskCheck = true := by decide
theorem masks_56_63 : ([56,57,58,59,60,61,62,63] : List Nat).all maskCheck = true := by decide
def cubes : List (Nat × Nat × Nat) := [(60,8,32), (60,24,16), (60,44,2), (62,16,52), (62,4,40), (58,2,2), (46,42,8), (54,38,2), (62,22,10), (62,62,6), (61,16,30), (61,40,3), (45,36,16), (61,4,52), (61,12,35), (61,28,36), (59,16,50), (59,8,53), (59,56,37), (63,48,57), (47,8,56), (31,8,49), (39,36,12), (55,36,15), (51,50,1), (27,18,8), (55,18,26), (47,34,39), (63,2,59), (47,10,17), (55,22,12), (63,46,22), (57,33,32), (61,41,13), (61,29,5), (51,33,16), (43,41,8), (55,49,38), (63,1,1), (63,33,58), (63,21,12), (63,53,10), (47,13,19), (59,19,32), (59,27,4), (55,51,16), (63,35,53), (31,19,1), (31,11,9), (63,7,3), (63,55,21), (47,15,4), (63,47,43)]
def exps : List Nat := [0, 1, 59, 2, 60, 40, 54, 3, 61, 32, 49, 41, 55, 19, 35, 4, 62, 52, 30, 33, 50, 12, 14, 42, 56, 16, 27, 20, 36, 23, 44, 5, 0, 58, 39, 53, 31, 48, 18, 34, 51, 29, 11, 13, 15, 26, 22, 43, 57, 38, 47, 17, 28, 10, 25, 21, 37, 46, 9, 24, 45, 8, 7, 6]
def decode (m : Nat) : Nat := cubes.foldl (fun a (c,v,o) => if m &&& c == v then a ||| o else a) 0
theorem shared_decoder : (List.range 64).all (fun m => decode m == exps.getD m 0) = true := by decide
def scalePower (e : Nat) : Nat := (List.range e).foldl (fun a _ => mul a 2) 1
theorem exponent_check : (List.range 63).all (fun k => scalePower (exps.getD (k+1) 0) == inv (alpha (k+1))) = true := by decide
theorem hmr_repay (a b m p : Bool) : Bool.xor (Bool.xor p (m && a && b)) (m && a && b) = p := by
  cases a <;> cases b <;> cases m <;> cases p <;> decide
theorem shear_repay (a b m n : Bool) : Bool.xor (m && Bool.xor a b) (n && b) = Bool.xor (m && a) (Bool.xor m n && b) := by
  cases a <;> cases b <;> cases m <;> cases n <;> decide
theorem local_paid : (103 : Nat)*64 - (94*64 + 6*63) = 198 := by decide
theorem two_lifetime_paid : (206 : Nat)*64 - (154*64 + 6*63) = 2950 := by decide
#print axioms six_product_phase
#print axioms inverse_check
#print axioms chart_check
#print axioms trace_check
#print axioms masks_0_7
#print axioms masks_8_15
#print axioms masks_16_23
#print axioms masks_24_31
#print axioms masks_32_39
#print axioms masks_40_47
#print axioms masks_48_55
#print axioms masks_56_63
#print axioms shared_decoder
#print axioms exponent_check
#print axioms hmr_repay
#print axioms shear_repay
#print axioms local_paid
#print axioms two_lifetime_paid
end TracePhase
