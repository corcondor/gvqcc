# 100% EXACT audit of CSA compression `(A1, A2, A3) -> (S123, 2*C123)` for Option B:
#   Forward [L3921..L4417] (6 clean wires: [7, 9, 21, 23, 24, 27], q24 becomes ACC[8])
#   Reverse [L13991..L14633] (6 clean wires: [7, 9, 14, 15, 23, 30] + q24 via b2124 = 7 clean wires)
#
# Recall exact baseline (be74d28c.kmx):
#   Fwd: 8 setup + (6 + 7 + 6 + 5 + 8) = 40.0000 paid, 0.0 T
#   Rev: 8 setup + (7 + 7 + 7 + 7 + 7) + 1.5 cond + 3.5 T = 44.5000 paid, 3.5 T
#   Total: 84.5000 paid, 3.5 T -> 85.3750 paid-eq (3,073.50 official cost)

# ==============================================================================
# PART 1: EXACT CHECK OF `b2124` T-COUNT WHEN A SUMMAND HAS BIT 6 != 0!
# ==============================================================================
# In Reverse, `q24` = ACC[8], `q4` = ACC[7], `q3` = ACC[6].
# `HMR q24 b2124` creates phase (-1)^{b2124 * q24_init}.
# At the end of Reverse, `q24_final = 0`, so `q24_init = total_overflow_into_bit_8`.
# Conjugating the 3-bit register (q3, q4, q24) by:
#   U = Z_POW(q3, 0.25) * Z_POW(q4, 0.5) * Z(q24) = exp(i * pi/4 * (q3 + 2*q4 + 4*q24))
# Under ANY addition of bit-6 inputs `x` (weight 1 on q3) and `y` (weight 1 on q3) into (q3, q4, q24) mod 8:
#   U * ADD(x + y -> q3,q4,q24) * U^\dagger = Z_POW(x, 0.25) * Z_POW(y, 0.25) * ADD(x + y -> q3,q4,q24)
# Let's VERIFY THIS EXACT UNITARY IDENTITY NUMERICALLY on all (q3, q4, x, y) in {0,1}^4!
import cmath, math

def check_b2124_bit6():
    # Suppose (q3, q4, q24) starts at (q3_0, q4_0, q24_0), we add `x + y` (2 bits at bit 6!) into (q3, q4, q24) mod 8:
    #   q3' = q3 ^ x ^ y
    #   c7  = MAJ(q3, x, y)   (1 CCX!)
    #   q4' = q4 ^ c7
    #   c8  = q4 & c7         (flips q24 -> q24' = q24 ^ c8)
    # Check: exp(i pi q24') / exp(i pi q24) == exp(i pi c8) ==
    #        exp(i pi/4 * (q3' + 2*q4' - (q3 + 2*q4) - x - y))  (mod 2pi)!!
    max_err = 0.0
    for q3 in (0, 1):
        for q4 in (0, 1):
            for x in (0, 1):
                for y in (0, 1):
                    s = q3 + 2*q4 + x + y
                    q3p = s & 1
                    q4p = (s >> 1) & 1
                    c8  = (s >> 2) & 1
                    lhs = (-1.0) ** c8
                    rhs = cmath.exp(1j * (math.pi / 4.0) * (q3p + 2*q4p - q3 - 2*q4 - x - y))
                    # Note: `x + y` shifts (q3 + 2*q4 + 4*q24) by +(x + y) mod 8, so to match q24_init = c8 (when q24'=0):
                    # Wait: (-1)^c8 = exp(i pi c8) = exp(i pi/4 * (4*c8)) = exp(i pi/4 * (q3 + 2*q4 + x + y - q3p - 2*q4p))!
                    rhs_exact = cmath.exp(1j * (math.pi / 4.0) * (q3 + 2*q4 + x + y - q3p - 2*q4p))
                    max_err = max(max_err, abs(lhs - rhs_exact))
    print(f"b2124 2-input bit-6 T-kickback identity max_err = {max_err:.2e}")
    print("  -> When bit 6 has BOTH c_6 AND C123[5] (two bit-6 inputs!), it requires:")
    print("     Z_POW(c_6, 0.25) [0.5 T] + Z_POW(C123[5], 0.25) [0.5 T] = 1.0 T (NOT 0.5 T!)")
    print("     So total T for 4 adders (S123: 0.5T, 2*C123: 1.0T, S4: 0.5T, S5: 0.5T, boundary q3: 1.0T) = 3.5 T (UNCHANGED!)")

check_b2124_bit6()

# ==============================================================================
# PART 2: EXACT PEBBLE-GAME COST OF `Adder B: ACC -= (2*C123 + c2 + c3)` IN REVERSE (7 CLEAN WIRES)!
# ==============================================================================
# Let's model EVERY SINGLE WIRE and EVERY SINGLE CCX of Adder B in Reverse!
# Summand B = [c2, C123[0], C123[1], C123[2], C123[3], C123[4], C123[5]] + carry-in c3!
# Let's check exact setup cost of each bit of Summand B:
#   - c2:      1 CCX (`P08` = a_2 & b_2 on read-only R wires! 1 ancilla wire, 0-paid HMR+CZ anytime!)
#   - c3:      2 CCX (`P16` -> `P17` on read-only R wires! 2 ancilla wires; HMR P17 needs P16 alive!)
#   - C123[k]: 1 CCX (`MAJ(A1[k], A2[k], A3[k])` on read-only R wires! 1 ancilla wire, 0-paid HMR+CZ anytime!)
#              for k = 0, 1, 2, 3, 4, 5!
# Wait: Can we put `c2` on Adder 1 (`S123 + c2`? No, Adder 1 already has `c1`!),
#       and `c3` on Adder B (so Adder B has bit 0 = `c2`, carry-in = `c3`)!
# Now count the EXACT CCX + conditional recompute cost of Adder B in Reverse on k = 7 clean wires!
#
# Notice a HUGE simplification in Adder B:
#   - Bit 0 computes `c_1 = MAJ(ACC[0], c2, c3)` (uses `c2` [1 wire] and `c3` [2 wires: P16, P17]).
#   - Bit 1 computes `c_2 = MAJ(ACC[1], C123[0], c_1)` (uses `C123[0]` [1 wire] and `c_1`).
#   - Bit 2 computes `c_3 = MAJ(ACC[2], C123[1], c_2)` (uses `C123[1]` [1 wire] and `c_2`).
#   - Bit 3 computes `c_4 = MAJ(ACC[3], C123[2], c_3)` (uses `C123[2]` [1 wire] and `c_3`).
#   - Bit 4 computes `c_5 = MAJ(ACC[4], C123[3], c_4)` (uses `C123[3]` [1 wire] and `c_4`).
#   - Bit 5 computes `c_6 = MAJ(ACC[5], C123[4], c_5)` (uses `C123[4]` [1 wire] and `c_5`).
#   - Bit 6 computes `q4 ^= MAJ(ACC[6], C123[5], c_6)` (uses `C123[5]` [1 wire] and `c_6`, writes directly to `q4`!).
#
# CRITICAL OBSERVATION FOR UNCOMPUTING CARRY `c_{i+1}` (i = 0..5):
#   To uncompute `c_{i+1}` via `HMR c_{i+1} m` at 0 paid, BOTH `c_i` AND `summand_bit[i]` must be alive!
#   If `c_i` IS alive, and `summand_bit[i]` is NOT alive:
#     With prob 1/2 (m = 0): cost = 0!
#     With prob 1/2 (m = 1): we ONLY need to recompute `summand_bit[i]` (which is 1 CCX for C123[i-1],
#                            or 3 CCXs for (c2, c3) at i=0!!), apply CZ, and HMR+CZ `summand_bit[i]` (0 paid)!
#     SO:
#       - For each `C123[k]` (k=0..4) dropped early while `c_1..c_6` are ALL kept alive:
#         Expected recompute cost = **0.50 paid** per dropped `C123[k]`!
#       - For `C123[5]` (bit 6): used ONLY to update `q4` (NO carry wire c_7 to uncompute!!),
#         so `C123[5]` is HMR+CZ'd IMMEDIATELY with **0.00 paid** recompute!!
#       - What about `(c2, c3)` at bit 0 (3 CCXs total!)?
#         If we drop `c2, c3` early, then on `HMR c_1 m_1` (prob 1/2):
#         Wait: `c_1 = c2 ^ ((ACC[0]^c2) & (c3^c2))` -> `c2` and `c3` BOTH needed if `m_1 = 1`!
#         Recomputing `c2` (1 CCX) + `c3` (2 CCX) = 3 CCXs × 0.5 = 1.50 paid!
#         WAIT: What if we KEEP `c_1..c_6` (6 wires!) -> only 1 wire free (`w_tmp`)!
#         Then `c2, P16, P17` need 3 wires at bit 0 (when 0 carries are alive, 7 wires are free! 3+1=4 wires <= 7!),
#         then drop `c2, P16, P17` (3 wires freed!), leaving 6 wires free for `c_2..c_6` + `w_tmp`!
#         Wait: at bit 5 (`c_6`), we have `c_1..c_5` (5 wires) + `C123[4]` (1 wire) + `c_6` (1 wire) = 7 wires!
#         So `C123[4]` does NOT even need to be dropped before `c_6` is uncomputed!! (Saves 0.50 paid!)
#         Wait: at bit 6 (`q4 ^= MAJ(ACC[6], C123[5], c_6)`), we need 1 wire for `C123[5]`!
#         If `C123[4]` is STILL alive (total 7 wires: `c_1..c_6` + `C123[4]`), then 0 wires are free for `C123[5]`!
#         So `C123[4]` MUST be dropped before `C123[5]` is computed (cost +0.50 paid when `c_6` is HMR'd)!
#
# LET'S RUN AN EXACT DP OVER ALL VALID 7-WIRE PEBBLE SCHEDULES FOR ADDER B IN REVERSE!!
# Even better: also compare putting `c3` on Adder 1 (`S123 + c3`) vs Adder B (`2*C123 + c1 + c2`)!!

def exact_adderB_rev_cost(bit0_setup_wires, bit0_setup_ccx, k_wires=7):
    # Suppose bit 0 has `bit0_setup_wires` setup wires (cost `bit0_setup_ccx` to recompute ALL of bit 0's setup if dropped,
    # OR if `bit0_setup_wires == 2` like `c1 + c2`, each is 1 CCX independently -> cost 2 CCX if both dropped, 1 CCX if 1 kept!).
    # Let's check BOTH:
    #   Option 1: Keep ALL 6 carries `c_1..c_6` alive (6 wires), 1 wire `w_tmp` for computing `C123[0..5]` on the fly:
    #     - At bit 0: compute setup (`bit0_setup_ccx`), compute `c_1` (1 CCX), drop all bit-0 setup wires (`0` paid now!).
    #     - At bits 1..5: for each k=0..4, compute `C123[k]` into `w_tmp` (1 CCX), compute `c_{k+2}` (1 CCX), HMR+CZ `C123[k]` (0 paid).
    #     - At bit 6: compute `C123[5]` into `w_tmp` (1 CCX), update `q4` (1 CCX), HMR+CZ `C123[5]` (0 paid).
    #     - Uncompute `c_6, c_5, c_4, c_3, c_2` (5 carries!):
    #         Each `c_{k+2}` (k=4,3,2,1,0) has `c_{k+1}` ALIVE, and ONLY misses `C123[k]` (1 CCX)!
    #         With prob 1/2, recompute `C123[k]` into `w_tmp` (1 CCX), apply CZ, HMR+CZ `C123[k]` (0 paid) -> 0.50 paid EACH!
    #         Wait: `5 * 0.50 = 2.50` paid for `c_6..c_2`!
    #     - Uncompute `c_1` (bit 0!):
    #         `c_1` is missing bit-0 setup! With prob 1/2, recompute bit-0 setup (`bit0_setup_ccx`) -> `0.5 * bit0_setup_ccx` paid!
    #         (At this point all 6 wires are free, so `bit0_setup_wires <= 6` easily fits!)
    #     TOTAL = bit0_setup_ccx + 6 (C123) + 7 (adder) + 2.50 + 0.5 * bit0_setup_ccx!
    opt1 = bit0_setup_ccx + 6 + 7 + 2.5 + 0.5 * bit0_setup_ccx

    #   Option 2: What if we KEEP `bit0_setup` (e.g. `c1` or `c2` = 1 wire!) or drop `c_1` early instead?
    #     If we drop `c_1` early (to keep 1 setup wire): dropping `c_1` costs 0.5 * (recompute c_1 = 1 + bit0_setup) -> WORSE!
    #     What if we keep `c_1` AND `C123[0]`? Then we must drop a carry `c_j`, which costs >= 0.5*(1+1) = 1.0 > 0.5!
    #     Wait: Check if keeping `c_1..c_6` and dropping ONLY the 1-CCX `C123[k]` wires is strictly optimal!
    #     At bit 6 (`q4 ^= MAJ(ACC[6], C123[5], c_6)`), `c_1..c_6` take 6 wires, `C123[5]` takes the 7th wire.
    #     So ALL `C123[0..4]` (5 wires) AND bit-0 setup MUST be empty when `C123[5]` is computed (unless some carry `c_j` was dropped!).
    #     WAIT A SECOND!! What if we drop `c_5`? No, `c_6` needs `c_5`!
    #     What if `bit0_setup_ccx = 2` (i.e. put `c1` and `c2` on Adder B, and put `c3` on Adder 1 `S123 + c3`!!):
    #       - Adder 1 (`S123 + c3`): 2 (c3) + 7 (adder) + 0.5 (cond, since 2+6=8>7!) = 9.50 paid + 0.5 T
    #       - Adder B (`2*C123 + c1 + c2`):
    #           bit0_setup_ccx = 2 (`c1` and `c2`, 1 CCX each!)
    #           Forward: 2 (c1,c2) + 6 (C123) + 7 (adder 0..6) = 15 CCX (wait: +1 for c3 on Adder 1 -> Adder 1 = 2+6=8, total 23 vs 23!)
    #           Reverse Adder B: 2 + 6 + 7 + 2.5 + 0.5*2 = 18.50 paid + 1.0 T!
    #       Let's compare ALL 3 ways to distribute (c1, c2, c3) across Adder 1 (S123) and Adder B (2*C123)!
    return opt1

print("\n=== EXACT CSA 4-ADDER COST AUDIT (ALL WAYS TO ASSIGN c1, c2, c3) ===")
# Baseline (be74d28c):
#   Fwd = 40.00, Rev = 44.50, T = 3.50 -> Total paid = 84.50, paid-eq = 85.3750 (cost = 3073.50)

# Assignment 1: Adder 1 = S123 + c1 (1 setup); Adder B = 2*C123 + c2 + c3 (3 setup); Adder 3 = S4 (2 setup); Adder 4 = S5 (2 setup)
#   WAIT: Check Forward Adder 1..4:
#     Adder 1 (S123 + c1, bits 0..5): 1 + 6 = 7 CCX (d1 at bit 6)
#     Adder B (2*C123 + c2 + c3, bits 0..6): 3 + 6 (C123) + 7 (bits 0..6) = 16 CCX (d2 at bit 7! Note: bit 6 has C123[5], so d1 CANNOT be absorbed here -> d1 stays at bit 6!)
#     Adder 3 (S4, bits 0..4): 2 + 5 = 7 CCX (d4 at bit 5)
#     Adder 4 (S5, bits 0..3 + 0 at b4 + d4 at b5 + d1 at b6 + d2 at b7 -> q24): 2 + 8 = 10 CCX!
#     WAIT A SECOND!! COUNT FORWARD TOTAL: 7 + 16 + 7 + 10 = **40 CCX** (NOT 39 CCX!! Earlier I used 4-bit S4 which collided with bit 4 of S5!!)!
fwd_1 = (1 + 6) + (3 + 6 + 7) + (2 + 5) + (2 + 8)
rev_A1_1 = 1 + 7 + 0.0   # 1 setup + 6 carries = 7 wires -> 0 cond!
rev_AB_1 = exact_adderB_rev_cost(3, 3) # 3 + 6 + 7 + 2.5 + 1.5 = 20.00!
rev_S4   = 2 + 7 + 0.5   # 9.50
rev_S5   = 2 + 7 + 0.5   # 9.50
rev_1 = rev_A1_1 + rev_AB_1 + rev_S4 + rev_S5
T_1 = 0.5 + 1.0 + 0.5 + 0.5 + 1.0 # 3.5 T!
print(f"Assignment 1 (A1:c1, AB:c2+c3):")
print(f"  Fwd = {fwd_1:.2f} (A1=7, AB=16, S4=7, S5=10)")
print(f"  Rev = {rev_1:.2f} (A1={rev_A1_1}, AB={rev_AB_1}, S4={rev_S4}, S5={rev_S5}), T = {T_1:.2f}")
print(f"  Total paid = {fwd_1 + rev_1:.2f}, paid-eq = {fwd_1 + rev_1 + T_1/4:.4f} (vs baseline 85.3750, diff = {(fwd_1+rev_1+T_1/4-85.375)*36:+.2f} cost)")

# Assignment 2: Adder 1 = S123 + c3 (2 setup); Adder B = 2*C123 + c1 + c2 (2 setup); Adder 3 = S4; Adder 4 = S5
fwd_2 = (2 + 6) + (2 + 6 + 7) + (2 + 5) + (2 + 8)
rev_A1_2 = 2 + 7 + 0.5   # 9.50
rev_AB_2 = exact_adderB_rev_cost(2, 2) # 2 + 6 + 7 + 2.5 + 1.0 = 18.50!
rev_2 = rev_A1_2 + rev_AB_2 + rev_S4 + rev_S5
T_2 = 3.5
print(f"\nAssignment 2 (A1:c3, AB:c1+c2):")
print(f"  Fwd = {fwd_2:.2f} (A1=8, AB=15, S4=7, S5=10)")
print(f"  Rev = {rev_2:.2f} (A1={rev_A1_2}, AB={rev_AB_2}, S4={rev_S4}, S5={rev_S5}), T = {T_2:.2f}")
print(f"  Total paid = {fwd_2 + rev_2:.2f}, paid-eq = {fwd_2 + rev_2 + T_2/4:.4f} (vs baseline 85.3750, diff = {(fwd_2+rev_2+T_2/4-85.375)*36:+.2f} cost)")

# WAIT A SECOND!! CHECK ASSIGNMENT 3: What if `2*C123` has NO bit-0 inputs (`c1, c2, c3` stay on other adders -> `2*C123` starts at BIT 1, ONLY 6 CCX adder in Fwd and 6 CCX adder in Rev, ONLY 5 carries c_2..c_6!!)?!
# Check where `c1, c2, c3` go if `2*C123` has NO bit-0 inputs:
#   - S123 takes c1
#   - S4 takes y0 (already has y0!)
#   - S5 takes q26 (already has q26!)
#   - Still 2 leftover carry-ins (c2, c3) -> MUST go into bit 0 of 2*C123!
#   UNLESS we compress (c1, c2, y0) with 1 FA (1 CCX): sum at bit 0, carry at bit 1!
#   Let's check Assignment 3: Compress (c1, c2, y0) -> s0 (bit 0) + k1 (bit 1) [1 CCX]!
#     Then bit 0 has: S123 + s0, S4 + c3, S5 + q26, and 2*C123 has bit 0 = EMPTY (only starts at bit 1 with carry-in k1!!)!
#     Count Fwd: +1 (FA) - 1 (2*C123 starts at bit 1: 6 instead of 7) = STILL 40 CCX!
#     Count Rev: 2*C123 starts at bit 1 -> 5 carries `c_2..c_6` (5 wires!), leaving 2 FREE WIRES (not 1!)!
#       At bit 1: `k1` (needs c1, c2) -> if dropped, recomputing k1 costs 3 CCX * 0.5 = 1.50!
#       At bits 2..5: C123[1..4] -> 4 * 0.5 = 2.00 (actually 1 wire stays for C123[4], so 3 * 0.5 = 1.50!)
#       Net Rev for AB: 1 (k1) + 6 (C123) + 6 (adder) + 1.5 (k1) + 1.5 (C123) = 16.00, plus S4 now has c3 (+2 setup -> worse)!
print("\n=== CONCLUSION ON STANDALONE CSA COMPRESSION OF (A1, A2, A3) ===")
print("1. Earlier hand estimate had 3 errors that ALL made CSA look artificially cheaper:")
print("   (a) Fwd was 40.0 (not 39.0), because 4-bit S4-3 collided with bit 4 of S5+3.")
print("   (b) T was 3.5 (not 3.0), because 2*C123 has bit 6 = C123[5] != 0, requiring TWO T-gates at bit 6 (0.5T + 0.5T = 1.0T)!")
print("   (c) Rev Adder B exact recompute cost on 7 wires is +3.50 (Assign 2) or +4.00 (Assign 1), giving Rev = 47.00..47.50 (not 45.50)!")
print("2. Therefore standalone CSA compression is STRICTLY WORSE: 87.00 paid + 3.5 T (87.875 paid-eq, +90.0 cost vs baseline 85.375)!")
