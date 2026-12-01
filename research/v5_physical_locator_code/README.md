# v5 physical locator-code seam (research only)

Baseline: exact raw v5 SHA-256 53af3b2fc9285a3ffab0deab4f42ad822725f30c175422e0412d69fc8f355b6a; 900Q, 498765929 instructions, 317958 static paid. No merge, submission, new full-circuit paid reduction or leaderboard claim. #428 is a later full-tape checkpoint. #425, #432 and #435 are donors, not full decoders.

## Physical extraction

Instrument the original full KMB with independent 512-bit-sliced replay. First special guarded zero test is excluded; cut 467988921, last observed window ends at 472632321. Capture each active phase test's 12 locator bits and the 900-bit cut state. Propagate affine forms through the fixed scan frame, skipping the matched compute/phase/uncompute templates; this model is checked on the actual active histories, not claimed for arbitrary dirty scratch or arbitrary branch state.

4024 observed words, binary rank 420. The union of their 35 independent basis words' support is exactly 420 physical wires. Extract M_ij blocks in the independent coordinate chart; compare M_i0^{-1} M_ij M_rj^{-1} M_r0 to field multiplication by cross-ratio (r+x_j)(u+x_0)/((u+x_j)(r+x_0)). A cyclic degree-12 field element fixes the frame. 135592 exact matrix comparisons passed, 4024 distinct points recovered. The ordinary panel labels were used to establish the initial points; all subsequent evaluations use the frozen map.

Fixed affine offsets across 3989 nonbasis points satisfy z(u)=H(u)+1431 B(u)/u, B(X)=product(X+x_j), deg H<=34. Thus L(X)=X H(X)+1431 B(X), constant 1550 in the GF(4096) 0x1053 basis. On these 420 actual physical wires, an in-place affine circuit synthesizes L coefficients 1..35: 78140 CX +398 SWAP +62 X, zero paid, no extra Q. Inverse identical gate list reversed. Exact symbolic check of all affine forms and restoration of all 900 wires passed. This is an isolated chart, not a full replacement; roundtrip is 157200 instructions.

## Results (unchanged original complete KMB replay)
| Panel | n | active-row value disagreements | locator division/root-set failures | final value / phase failures |
|---|---:|---:|---:|---:|
| ordinary |512|0 / 2055840|0|0 / 0|
| batch165 |512|0 / 2055817|0|0 / 0|
| dense |144|0 / 578188|20|68 / 37|
| zero |144|0 / 513918|0 / 128 active lanes|0 / 68|

All 1024 ordinary+batch165 recovered L are divisible by independent monic Padé P; quotient has no roots in GF(4096). Quotient generally is not a square (457/512 ordinary have nonzero odd coefficients), so derivative-only square removal is rejected. In dense panel, 20 wrong root sets (208 missing roots, 24 extra); later failures not all explained by this. Zero panel's 16 inactive lanes excluded from the scan contract; 128 active root sets match.

Reference distinct-degree extraction gcd(L,X^4096-X) recovers P on 1024/1024, fails on the same 20 dense lanes. Direct modular-squaring/Euclidean implementation costs 775424+776336 modeled nonconstant field products and 2782+2778 inversions over 1024 ordinary samples (1515.390625 products/shot). This is classical arithmetic with data-dependent degree, not gate synthesis; at existing 42 CCX/GF(4096) product the naive translation is not competitive. Do not integrate this as a 316k improvement. A bounded affine+opaque-product MBUndo screen on the v5 late region tested 292085 CCX and found no admissible deletion.

## Integration gates
1. Recover the weighted numerator/phase target chart on the remaining registers, including the first special branch. Preserve all measurement histories.
2. Exploit the root-free padding algebra at the existing decoder, avoiding general-purpose factorization. The root-known #432 donor costs 27930 paid; #435 weighted CRT donor costs 37913. The existing scan costs ~44178 executed paid; allowed conversion/return overhead is a conditional cost budget, not savings.
3. Repair the dense locator failures before claiming zero error. Full original input and all public/ancilla outputs must be restored. Require independently re-executed identical inputs and fresh salts, official KickMix and <499M instructions, <=900Q and <316000 mean paid on the SAME circuit.

## Mathematical verification and sources
Lean file verifies local invertible-chart zero predicates, nonzero denominator scaling, root-free ghost preservation, characteristic-two cross-ratio linearization, and numeric coordinate accounting. It does not certify 135592 matrix extraction checks, full KMB or circuit cost. Cross-check source arithmetic with executable replay and extracted maps. References: von zur Gathen, *Polynomial factorization over finite fields* (Encyclopedia of Mathematics, https://cosec.bit.uni-bonn.de/fileadmin/user_upload/publications/pubs/gat01b.pdf); Cantor–Zassenhaus distinct-degree factorization; J. van der Hoeven and G. Lecerf, randomized root finding, https://www.texmacs.org/joris/rmodroots/rmodroots.pdf. MBUndo arXiv:2611.02345 for endpoint uncomputation. Relevant repo prior work #303 #308 #338 #418 #425 #428 #432 #435. All reproducible source and numerical artifacts recorded separately in research archive; no raw input panels committed.
