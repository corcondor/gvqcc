import Std
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace StreamedAdjoint
section Generic
variable {R : Type}
theorem recover_row (add mul : R → R → R) (zero one : R)
    (aa : ∀ x y z, add (add x y) z = add x (add y z))
    (zz : ∀ x, add x x = zero)
    (az : ∀ x, add x zero = x)
    (ma : ∀ x y z, mul (mul x y) z = mul x (mul y z))
    (ou : ∀ x, mul one x = x)
    (wi w q prod : R) (h : mul wi w = one) :
    mul wi (add (add (mul w q) prod) prod) = q := by
  rw [aa, zz, az, ← ma, h, ou]
end Generic

def x (a b : Bool) := Bool.xor a b
def m (a b : Bool) := Bool.and a b
theorem mask_linearity (c a b : Bool) :
    m c (x a b) = x (m c a) (m c b) := by
  cases c <;> cases a <;> cases b <;> decide
theorem phase_repay (coin s p : Bool) :
    x (m coin (x s p)) (x (m coin s) (m coin p)) = false := by
  cases coin <;> cases s <;> cases p <;> decide
theorem phase_repay_state (old coin s p : Bool) :
    x (x old (m coin (x s p))) (x (m coin s) (m coin p)) = old := by
  cases old <;> cases coin <;> cases s <;> cases p <;> decide

def gmul : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b =>
    Nat.xor (if b % 2 = 1 then a else 0)
      (gmul n (if a < 2048 then a*2 else Nat.xor (a*2) 4179) (b/2))
def fmul (a b : Nat) := gmul 12 a b
def bit (x i : Nat) := x / (2^i) % 2 == 1
def tensor : List (Nat × Nat × Nat) := [(321,321,2933),(272,272,1447),(2016,2016,2420),(81,81,3794),(1697,1697,3283),(1776,1776,1958),(3855,3855,1022),(592,592,3494),(608,608,2315),(3423,3423,3672),(3439,3439,1197),(48,48,1875),(2617,2617,3352),(2282,2282,301),(1636,1636,225),(723,723,3125),(3165,3165,460),(3726,3726,3284),(3879,3879,99),(2162,2162,2384),(156,156,1263),(1877,1877,2355),(4027,4027,3519),(2286,2286,3548),(393,393,1755),(820,820,439),(510,510,762),(701,701,1900),(119,119,845),(714,714,1430),(3943,3943,3),(2300,2300,1275),(3982,3982,3570),(1947,1947,1272),(233,233,2313),(1906,1906,2314),(729,729,1070),(318,318,415),(218,218,2936),(999,999,1457),(515,515,2791),(484,484,3785)]
def coeff (i j : Nat) :=
  tensor.foldl (fun s (a,b,c) => if bit a i && bit b j then Nat.xor s c else s) 0
theorem tensor42 : tensor.length = 42 ∧
  (List.range 12).all (fun i => (List.range 12).all
    (fun j => coeff i j == fmul (2^i) (2^j))) = true := by decide

def weights : List (Nat × Nat) := [(23,358),(47,1467),(59,2114),(74,355),(119,2525),(136,1448),(150,1376),(219,227),(268,547),(310,2659),(334,62),(364,852),(378,2589),(386,2712),(388,3267),(392,164),(451,3345),(455,3094),(475,2509),(493,2019),(500,912),(501,3634),(528,1003),(575,2474),(580,605),(642,3033),(692,3364),(724,272),(741,273),(775,2358),(791,1846),(813,2831),(830,2821),(845,2310),(850,2418),(851,252),(884,400),(946,3357),(953,1553),(969,2244),(978,4059),(1010,749),(1022,3807),(1030,2982),(1108,1097),(1265,3862),(1301,3609),(1305,3786),(1309,1629),(1326,2213),(1346,2354),(1352,2540),(1367,3724),(1371,2661),(1403,1128),(1404,1248),(1444,1279),(1499,2433),(1510,1069),(1545,1006),(1597,1834),(1609,3008),(1665,2700),(1670,3647),(1907,1604),(1997,2015),(2065,1746),(2115,2912),(2192,2490),(2200,148),(2240,1694),(2294,2976),(2297,2787),(2325,778),(2340,1764),(2364,2183),(2366,3911),(2371,1480),(2398,2557),(2430,3546),(2472,929),(2512,2895),(2536,747),(2627,2300),(2640,3846),(2649,3781),(2663,824),(2754,3588),(2803,2052),(2821,830),(2842,1431),(2963,2129),(2972,1599),(2974,3600),(2976,2294),(2986,1872),(3015,3642),(3031,557),(3032,986),(3069,3341),(3074,1386),(3112,3704),(3221,2268),(3281,83),(3303,452),(3317,1292),(3327,3795),(3345,451),(3350,2152),(3365,2134),(3401,708),(3402,3826),(3448,2193),(3501,3531),(3508,1389),(3536,100),(3537,123),(3554,1905),(3599,27),(3676,763),(3757,1458),(3762,1025),(3766,3685),(3772,3175),(3778,1217),(3787,2568),(3807,1022),(3821,3248),(3828,629),(3831,1983),(3832,120),(3858,1229),(3917,1302),(3961,1804),(4017,1598),(4024,3519),(4026,2983),(4033,261),(4049,2219),(4055,3181),(4074,1469),(4085,76),(4087,933)]
theorem all_public_inverse :
    weights.length = 143 ∧ weights.all (fun (w, wi) => fmul wi w == 1) = true := by decide
theorem all_width_and_cost :
    (853+24+12 : Nat) = 889 ∧ (900-889 : Nat) = 11 ∧
    (List.range 10).foldl (fun s j => s+25+j) 0 = 295 ∧
    295*42 = (12390 : Nat) ∧ 275*12 = (3300 : Nat) := by decide
#print axioms recover_row
#print axioms mask_linearity
#print axioms phase_repay
#print axioms phase_repay_state
#print axioms tensor42
#print axioms all_public_inverse
#print axioms all_width_and_cost
end StreamedAdjoint
