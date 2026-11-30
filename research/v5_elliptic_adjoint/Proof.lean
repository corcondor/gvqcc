import Std
set_option warningAsError true
set_option maxHeartbeats 0
set_option maxRecDepth 20000
namespace V5Elliptic

-- #394 donor coefficients and physical v5 seam starting at operation 465114422.
-- These are basis certificates, not a whole-KMB semantics proof.
def gf12Aux : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b =>
    let next := if Nat.testBit a 11 then Nat.xor (2*a) 4179 else 2*a
    Nat.xor (if Nat.testBit b 0 then a else 0) (gf12Aux n next (b/2))
def gf12 (a b : Nat) : Nat := gf12Aux 12 a b
def donor : List (Nat × Nat × Nat) := [
  (16, 16, 285),
  (2636, 2636, 66),
  (2652, 2652, 351),
  (3871, 3871, 3465),
  (3892, 3892, 362),
  (43, 43, 3299),
  (3519, 3519, 1680),
  (2758, 2758, 1085),
  (1913, 1913, 685),
  (1071, 1071, 140),
  (396, 396, 142),
  (1443, 1443, 2),
  (3061, 3061, 1468),
  (1256, 1256, 1537),
  (3869, 3869, 957),
  (417, 417, 2327),
  (2046, 2046, 2155),
  (1631, 1631, 380),
  (459, 459, 1044),
  (464, 464, 2075),
  (27, 27, 3087),
  (527, 527, 445),
  (2444, 2444, 2852),
  (2947, 2947, 2713),
  (1381, 1381, 379),
  (3598, 3598, 2951),
  (2923, 2923, 3017),
  (1790, 1790, 2245),
  (3324, 3324, 309),
  (2562, 2562, 834),
  (923, 923, 2494),
  (754, 754, 2738),
  (361, 361, 2187),
  (935, 935, 3114),
  (3246, 3246, 778),
  (3849, 3849, 1096),
  (308, 308, 3466),
  (2318, 2318, 2920),
  (2106, 2106, 3712),
  (659, 659, 416),
  (1440, 1440, 2146),
  (1843, 1843, 2760)
]
def oldTerms : List (Nat × Nat × Nat) := [
  (2312, 69, 64),
  (2047, 4031, 16),
  (3831, 4090, 80),
  (408, 263, 2),
  (2816, 84, 2048),
  (2712, 339, 2050),
  (2555, 3439, 128),
  (1418, 1159, 1),
  (3185, 2536, 129),
  (2385, 2404, 8),
  (1186, 1162, 1024),
  (3571, 3566, 1032),
  (1573, 2712, 256),
  (2571, 3153, 4),
  (3118, 1737, 260),
  (1027, 3200, 32),
  (2980, 606, 512),
  (4007, 3806, 544),
  (757, 2874, 1576),
  (596, 816, 1056),
  (161, 2058, 520),
  (52, 776, 459),
  (4072, 255, 3165),
  (4060, 1015, 3478),
  (2066, 1344, 2665),
  (286, 1797, 3322),
  (2316, 581, 1683),
  (3795, 3570, 2030),
  (103, 3624, 3569),
  (3764, 986, 2591),
  (3492, 718, 660),
  (795, 3349, 997),
  (3775, 4059, 369),
  (237, 2603, 727),
  (3659, 3313, 2869),
  (3750, 1754, 2530),
  (4062, 2039, 257),
  (2468, 590, 389),
  (1658, 1465, 132),
  (3472, 454, 3303),
  (355, 3116, 4024),
  (3315, 3562, 863)
]
def mappedTerms : List (Nat × Nat × Nat) := [
  (2526, 1510, 2049),
  (792, 1100, 131),
  (2758, 426, 2178),
  (3105, 2563, 2200),
  (3990, 1838, 1107),
  (951, 3373, 3275),
  (3639, 2863, 1089),
  (1314, 3600, 1177),
  (2837, 1343, 216),
  (1429, 1797, 368),
  (396, 1344, 868),
  (1049, 581, 532),
  (1213, 2885, 2557),
  (14, 352, 1766),
  (1203, 2597, 3867),
  (1273, 2805, 23),
  (2274, 2178, 2515),
  (3099, 631, 2500),
  (61, 2373, 125),
  (2796, 2522, 2017),
  (2769, 159, 1948),
  (3035, 1247, 3553),
  (1710, 2920, 1982),
  (3445, 4023, 2655),
  (157, 357, 2980),
  (1428, 1828, 2984),
  (1289, 1601, 1803),
  (2454, 1286, 519),
  (162, 2064, 1799),
  (2356, 3350, 2479),
  (2315, 1123, 2467),
  (1334, 3892, 3247),
  (3133, 2903, 3748),
  (1215, 2933, 3928),
  (1922, 1544, 3214),
  (829, 3453, 2783),
  (1602, 648, 366),
  (2582, 302, 2313),
  (3156, 934, 3552),
  (765, 2557, 3638),
  (3476, 1830, 1415),
  (3945, 3803, 1855)
]
def evalTensor (terms : List (Nat × Nat × Nat)) (i j : Nat) : Nat :=
  terms.foldl (fun acc t => if Nat.testBit t.1 i && Nat.testBit t.2.1 j then Nat.xor acc t.2.2 else acc) 0
def donorRow (i : Nat) : Bool :=
  (List.range 12).all fun j => evalTensor donor i j == gf12 (2^i) (2^j)
def seamRow (i : Nat) : Bool :=
  (List.range 12).all fun j => evalTensor oldTerms i j == evalTensor mappedTerms i j
theorem donor_row_0 : donorRow 0 = true := by decide
theorem seam_row_0 : seamRow 0 = true := by decide
theorem donor_row_1 : donorRow 1 = true := by decide
theorem seam_row_1 : seamRow 1 = true := by decide
theorem donor_row_2 : donorRow 2 = true := by decide
theorem seam_row_2 : seamRow 2 = true := by decide
theorem donor_row_3 : donorRow 3 = true := by decide
theorem seam_row_3 : seamRow 3 = true := by decide
theorem donor_row_4 : donorRow 4 = true := by decide
theorem seam_row_4 : seamRow 4 = true := by decide
theorem donor_row_5 : donorRow 5 = true := by decide
theorem seam_row_5 : seamRow 5 = true := by decide
theorem donor_row_6 : donorRow 6 = true := by decide
theorem seam_row_6 : seamRow 6 = true := by decide
theorem donor_row_7 : donorRow 7 = true := by decide
theorem seam_row_7 : seamRow 7 = true := by decide
theorem donor_row_8 : donorRow 8 = true := by decide
theorem seam_row_8 : seamRow 8 = true := by decide
theorem donor_row_9 : donorRow 9 = true := by decide
theorem seam_row_9 : seamRow 9 = true := by decide
theorem donor_row_10 : donorRow 10 = true := by decide
theorem seam_row_10 : seamRow 10 = true := by decide
theorem donor_row_11 : donorRow 11 = true := by decide
theorem seam_row_11 : seamRow 11 = true := by decide
theorem counts : donor.length = 42 ∧ oldTerms.length = 42 ∧ mappedTerms.length = 42 := by decide
theorem dirty_shear (z p : Bool) : ((z ^^ p) ^^ p) = z := by cases z <;> cases p <;> decide
theorem phase_pull (m z p : Bool) : (m && (z ^^ p)) = ((m && z) ^^ (m && p)) := by cases m <;> cases z <;> cases p <;> decide
theorem guarded_splice (g z p q : Bool) (h : p = q) : (z ^^ (g && p)) = (z ^^ (g && q)) := by rw [h]
theorem kernel_term (m l r : Bool) (h : m = false) : (m && (l && r)) = false := by rw [h]; rfl
#print axioms donor_row_0
#print axioms seam_row_0
#print axioms donor_row_1
#print axioms seam_row_1
#print axioms donor_row_2
#print axioms seam_row_2
#print axioms donor_row_3
#print axioms seam_row_3
#print axioms donor_row_4
#print axioms seam_row_4
#print axioms donor_row_5
#print axioms seam_row_5
#print axioms donor_row_6
#print axioms seam_row_6
#print axioms donor_row_7
#print axioms seam_row_7
#print axioms donor_row_8
#print axioms seam_row_8
#print axioms donor_row_9
#print axioms seam_row_9
#print axioms donor_row_10
#print axioms seam_row_10
#print axioms donor_row_11
#print axioms seam_row_11
#print axioms counts
#print axioms dirty_shear
#print axioms phase_pull
#print axioms guarded_splice
#print axioms kernel_term
end V5Elliptic
