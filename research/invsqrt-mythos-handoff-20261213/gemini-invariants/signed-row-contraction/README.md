# Eight-row signed accumulator contraction (2026-12-14, research only)

Parent be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d, 36Q, 33 general rotations, 1420.5 expected paid. Original circuit builder Syed Asad Ali (Apache-2.0); preserve upstream NOTICE/LICENSE. No raw KMB republished, no new candidate or official rerun.

Actual native zero-based intervals: [14619,16083) 121 CCX,106 HMR; [18355,19360) 81 CCX,77 HMR. The uniform eight-row subinterval [15188,15988) has 64 CCX and 56 HMR, 100 instructions per row.

Define the little-endian word W_i by register order [29,25,31,22,32,0,3,4,19,2,11,6,5,10,33,12,20,8] at boundary 15188+100i. Define A by [35,16,34,21,18,1,27], s_i by bit 10+i of W_0, S_i=sum_{j<i} 2^j s_j, G_i=W_i XOR 2^{i+7}, R0=(G0 mod 1024)-1024*bit9(W0), Q=2A+257. The word A and the current sign at each row are unchanged before use.

## Exact invariants

Let u be bit i of W_i, X be its bits i+1..i+9 as a 9-bit word, and Y the corresponding output. For sigma=1-2s_i, z=(X XOR 64)+sigma*(A+128)+u-s_i. Y XOR 128 = z mod 512, and the retired bit is 1 XOR u. The modular wrap correction k_i=floor(z/512) satisfies k_i=s_{i-1}-s_i, where s_{-1}=bit9(W0). Verified all 3,133,452 legal inputs for all eight rows, no failures. Therefore

G_(i+1)-G_i = 2^i sigma Q - 2^(i+10) k_i,
G_i = R0+Q(2^i-1-2S_i) mod 2^(10+i),
G8 = R0+Q(255-2S8) mod 2^18.

The second formula is a congruence. The final one is an 18-bit residue equality. Thus eight-row data computation is a signed bilinear output map. The carry corrections telescope and need not be separately computed for the final data. The original 8-row boundary trace contains all 128 A words and 256 S words; no constant-folding of either input is assumed.

## Phase observers

At row i and j=1..7 the old-measurement Z predicate equals bit_(i+j+1)(G_i) XOR bit_(i+j+1)(G_(i+1)) XOR a*_j, with a*_j=bit_j(A) for j<7 and a*_7=1. All 56 predicates, 175473312 input-coefficient comparisons, passed. Their conditions are 56 distinct independent HMR coin variables. For each internal boundary combine the two coefficients for each common bit by classical XOR, reducing 112 prefix-bit references to 70 distinct references; this is not a paid-gate saving.

Four disjoint two-row blocks: a sum of entry/exit Z/CZ functions (no mixed products across time cuts) represents 2 of 8 distinct intermediate prefix-bit observers per pair, all 8 witnesses validated on the full domain. Remaining 24 targets outside the tested sampled span, not a universal bound. New internal HMR repayment and physical width remain open.

## Next synthesis

Group two signed digits: sigma_i+2sigma_(i+1) in {-3,-1,1,3}. Generate shared Q and 3Q, then implement four two-row updates with intermediate phase obligations above. Do not assume quantum sign bits are classical or free controls. Include precomputation, work allocation, erase and phase debt in the cost. 64 paid is the comparison for the eight rows; this audit has not reduced it. First and last irregular rows are not covered.

Route A is not discarded, but #132 had 6998 CCX for a first product; #138 and #158 partial arithmetic improved substantially without a complete competitive oracle; #155's 17x16 MAC schoolbook 288 CCX vs Booth 321 CCX shows radix recoding is not automatically cheaper. #139 and #176 are relevant arithmetic contraction methods, #202 is a different isolated ABI. References: https://github.com/corcondor/gvqcc/pull/132 and analogous PR numbers.

The complete locally run Python audit, pinned-parser dependency, exact receipt JSON and logs are in the conversation archive invsqrt36_signed_row_contraction_research.zip. No KMB inside. No new official PASS, submission, merge or score improvement.