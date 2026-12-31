import Std
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace HermitianChart
def xtime (x : Nat) : Nat := if x < 2048 then 2*x else Nat.xor (2*x) 4179
def mulAux : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b => Nat.xor (if b % 2 == 1 then a else 0) (mulAux n (xtime a) (b/2))
def mul (a b : Nat) : Nat := mulAux 12 a b
def traceAux : Nat → Nat → Nat
  | 0, _ => 0
  | n+1, a => Nat.xor a (traceAux n (mul a a))
def parityAux : Nat → Nat → Nat → Bool
  | 0, _, _ => false
  | n+1, a, x => Bool.xor (a % 2 == 1 && x % 2 == 1) (parityAux n (a/2) (x/2))
def parity (a x : Nat) : Bool := parityAux 12 a x
def chartNorm (x : Nat) : Bool :=
  Bool.xor (Bool.xor (Bool.xor (Bool.xor
   (parity 844 x || parity 440 x)
   (parity 2622 x || parity 1336 x))
   (parity 2626 x || parity 1048 x))
   (parity 3584 x || parity 696 x))
   (parity 1568 x || parity 2048 x)
def fastCubeTrace (x : Nat) : Bool := parity 2048 (mul (mul x x) x)
def chartOK (x : Nat) : Bool := chartNorm x == fastCubeTrace x
theorem trace_basis : ((List.range 12).all (fun i => traceAux 12 (2^i) == (if i == 11 then 1 else 0))) = true := by decide
#print axioms trace_basis
theorem chart_0 : ((List.range 64).all (fun j => chartOK (0+j))) = true := by decide
#print axioms chart_0
theorem chart_1 : ((List.range 64).all (fun j => chartOK (64+j))) = true := by decide
#print axioms chart_1
theorem chart_2 : ((List.range 64).all (fun j => chartOK (128+j))) = true := by decide
#print axioms chart_2
theorem chart_3 : ((List.range 64).all (fun j => chartOK (192+j))) = true := by decide
#print axioms chart_3
theorem chart_4 : ((List.range 64).all (fun j => chartOK (256+j))) = true := by decide
#print axioms chart_4
theorem chart_5 : ((List.range 64).all (fun j => chartOK (320+j))) = true := by decide
#print axioms chart_5
theorem chart_6 : ((List.range 64).all (fun j => chartOK (384+j))) = true := by decide
#print axioms chart_6
theorem chart_7 : ((List.range 64).all (fun j => chartOK (448+j))) = true := by decide
#print axioms chart_7
theorem chart_8 : ((List.range 64).all (fun j => chartOK (512+j))) = true := by decide
#print axioms chart_8
theorem chart_9 : ((List.range 64).all (fun j => chartOK (576+j))) = true := by decide
#print axioms chart_9
theorem chart_10 : ((List.range 64).all (fun j => chartOK (640+j))) = true := by decide
#print axioms chart_10
theorem chart_11 : ((List.range 64).all (fun j => chartOK (704+j))) = true := by decide
#print axioms chart_11
theorem chart_12 : ((List.range 64).all (fun j => chartOK (768+j))) = true := by decide
#print axioms chart_12
theorem chart_13 : ((List.range 64).all (fun j => chartOK (832+j))) = true := by decide
#print axioms chart_13
theorem chart_14 : ((List.range 64).all (fun j => chartOK (896+j))) = true := by decide
#print axioms chart_14
theorem chart_15 : ((List.range 64).all (fun j => chartOK (960+j))) = true := by decide
#print axioms chart_15
theorem chart_16 : ((List.range 64).all (fun j => chartOK (1024+j))) = true := by decide
#print axioms chart_16
theorem chart_17 : ((List.range 64).all (fun j => chartOK (1088+j))) = true := by decide
#print axioms chart_17
theorem chart_18 : ((List.range 64).all (fun j => chartOK (1152+j))) = true := by decide
#print axioms chart_18
theorem chart_19 : ((List.range 64).all (fun j => chartOK (1216+j))) = true := by decide
#print axioms chart_19
theorem chart_20 : ((List.range 64).all (fun j => chartOK (1280+j))) = true := by decide
#print axioms chart_20
theorem chart_21 : ((List.range 64).all (fun j => chartOK (1344+j))) = true := by decide
#print axioms chart_21
theorem chart_22 : ((List.range 64).all (fun j => chartOK (1408+j))) = true := by decide
#print axioms chart_22
theorem chart_23 : ((List.range 64).all (fun j => chartOK (1472+j))) = true := by decide
#print axioms chart_23
theorem chart_24 : ((List.range 64).all (fun j => chartOK (1536+j))) = true := by decide
#print axioms chart_24
theorem chart_25 : ((List.range 64).all (fun j => chartOK (1600+j))) = true := by decide
#print axioms chart_25
theorem chart_26 : ((List.range 64).all (fun j => chartOK (1664+j))) = true := by decide
#print axioms chart_26
theorem chart_27 : ((List.range 64).all (fun j => chartOK (1728+j))) = true := by decide
#print axioms chart_27
theorem chart_28 : ((List.range 64).all (fun j => chartOK (1792+j))) = true := by decide
#print axioms chart_28
theorem chart_29 : ((List.range 64).all (fun j => chartOK (1856+j))) = true := by decide
#print axioms chart_29
theorem chart_30 : ((List.range 64).all (fun j => chartOK (1920+j))) = true := by decide
#print axioms chart_30
theorem chart_31 : ((List.range 64).all (fun j => chartOK (1984+j))) = true := by decide
#print axioms chart_31
theorem chart_32 : ((List.range 64).all (fun j => chartOK (2048+j))) = true := by decide
#print axioms chart_32
theorem chart_33 : ((List.range 64).all (fun j => chartOK (2112+j))) = true := by decide
#print axioms chart_33
theorem chart_34 : ((List.range 64).all (fun j => chartOK (2176+j))) = true := by decide
#print axioms chart_34
theorem chart_35 : ((List.range 64).all (fun j => chartOK (2240+j))) = true := by decide
#print axioms chart_35
theorem chart_36 : ((List.range 64).all (fun j => chartOK (2304+j))) = true := by decide
#print axioms chart_36
theorem chart_37 : ((List.range 64).all (fun j => chartOK (2368+j))) = true := by decide
#print axioms chart_37
theorem chart_38 : ((List.range 64).all (fun j => chartOK (2432+j))) = true := by decide
#print axioms chart_38
theorem chart_39 : ((List.range 64).all (fun j => chartOK (2496+j))) = true := by decide
#print axioms chart_39
theorem chart_40 : ((List.range 64).all (fun j => chartOK (2560+j))) = true := by decide
#print axioms chart_40
theorem chart_41 : ((List.range 64).all (fun j => chartOK (2624+j))) = true := by decide
#print axioms chart_41
theorem chart_42 : ((List.range 64).all (fun j => chartOK (2688+j))) = true := by decide
#print axioms chart_42
theorem chart_43 : ((List.range 64).all (fun j => chartOK (2752+j))) = true := by decide
#print axioms chart_43
theorem chart_44 : ((List.range 64).all (fun j => chartOK (2816+j))) = true := by decide
#print axioms chart_44
theorem chart_45 : ((List.range 64).all (fun j => chartOK (2880+j))) = true := by decide
#print axioms chart_45
theorem chart_46 : ((List.range 64).all (fun j => chartOK (2944+j))) = true := by decide
#print axioms chart_46
theorem chart_47 : ((List.range 64).all (fun j => chartOK (3008+j))) = true := by decide
#print axioms chart_47
theorem chart_48 : ((List.range 64).all (fun j => chartOK (3072+j))) = true := by decide
#print axioms chart_48
theorem chart_49 : ((List.range 64).all (fun j => chartOK (3136+j))) = true := by decide
#print axioms chart_49
theorem chart_50 : ((List.range 64).all (fun j => chartOK (3200+j))) = true := by decide
#print axioms chart_50
theorem chart_51 : ((List.range 64).all (fun j => chartOK (3264+j))) = true := by decide
#print axioms chart_51
theorem chart_52 : ((List.range 64).all (fun j => chartOK (3328+j))) = true := by decide
#print axioms chart_52
theorem chart_53 : ((List.range 64).all (fun j => chartOK (3392+j))) = true := by decide
#print axioms chart_53
theorem chart_54 : ((List.range 64).all (fun j => chartOK (3456+j))) = true := by decide
#print axioms chart_54
theorem chart_55 : ((List.range 64).all (fun j => chartOK (3520+j))) = true := by decide
#print axioms chart_55
theorem chart_56 : ((List.range 64).all (fun j => chartOK (3584+j))) = true := by decide
#print axioms chart_56
theorem chart_57 : ((List.range 64).all (fun j => chartOK (3648+j))) = true := by decide
#print axioms chart_57
theorem chart_58 : ((List.range 64).all (fun j => chartOK (3712+j))) = true := by decide
#print axioms chart_58
theorem chart_59 : ((List.range 64).all (fun j => chartOK (3776+j))) = true := by decide
#print axioms chart_59
theorem chart_60 : ((List.range 64).all (fun j => chartOK (3840+j))) = true := by decide
#print axioms chart_60
theorem chart_61 : ((List.range 64).all (fun j => chartOK (3904+j))) = true := by decide
#print axioms chart_61
theorem chart_62 : ((List.range 64).all (fun j => chartOK (3968+j))) = true := by decide
#print axioms chart_62
theorem chart_63 : ((List.range 64).all (fun j => chartOK (4032+j))) = true := by decide
#print axioms chart_63
end HermitianChart
