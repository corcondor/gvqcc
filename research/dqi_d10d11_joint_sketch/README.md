# D10-D11: exact dual gauge search and joint randomized residual contraction

Research only, do not submit. Parent adopted 316k lineage raw SHA256
429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0.
No change to main or the adopted candidate. This PR uses #354 as research base,
but the full Exact8 experiment is on the adopted raw KMB, not the #354 guard circuit.

## Full physical circuit: Exact8
Recovered all 4025 distinct GF4096 row coefficients (including virtual zero).
Physical seam: instruction 391392924, existing scope 692730. Residual
NORMAL=154959, lambda=693595, best=693607, mu=693619. Multiplication must
use the transpose M_c^T of the polynomial-basis multiplication matrix
in physical dual coordinates, not M_c. Wrong-coordinate experiment rejected.
Recompute the incumbent exact zero count s(lambda,mu) on all 4025 rows.
Ordinary panel incumbent stored count sums to 4206; exact support sums to 4399.
First optimize the degree-70 orbit with nu=lambda+M_2131^T mu fixed,
then consider eight public design-seeded anchors
3187,3110,1655,599,2741,3191,337,3527. For anchor a sort the exact slopes
M_(c_i+c_a)^(-T)(r_i+r_a), ignoring zero slopes; accept strictly greater exact
support. This is probabilistic candidate search, not probabilistic phase evaluation.
Anchor schedule fixed before testing. The unrestricted anchor search can change
the degree-71 coefficient; equality of phase on every faulty decoder input
is NOT proved. Dense panel has four phase differences on already failing lanes.

Patch inserts only classical operations. All original quantum opcodes and
register definitions retained. Final raw SHA256:
7f31127dcb8ace6b7735ee66e45e3011b6ae47bba1c184d59d0438afe27f1938.
Compressed zstd SHA256:
24f93e3510ddf8140fe8e1b8f474556c053f3b2d70512101a69ac1046740beeb.
Q=900, B=844886, static paid=317994, instructions=549182227
(parent 437614889, increase 111567338). Support sum 4399 -> 4534.
Independent bit-parallel execution of both serialized complete circuits
(same fixtures and HMR seeds; not official KickMix):

| Panel | n | Parent paid total | Exact8 paid total | Parent -> new value/phase/dirty/mask/union errors |
|---|---:|---:|---:|---|
| ordinary | 512 | 161837651 | 161836815 | 0/0/0/0/0 -> 0/0/0/0/0 |
| Batch165 | 512 | 161856322 | 161855618 | 0/0/0/0/0 -> 0/0/0/0/0 |
| dense | 144 | 45518308 | 45518077 | 68/38/0/0/70 -> 68/38/0/0/70 |
| zero | 144 | 40458077 | 40458000 | 0/68/0/0/68 -> 0/68/0/0/68 |

Ordinary mean 316089.162109375 -> 316087.529296875; 68 improved,
444 unchanged, none higher, max saving 22. Batch165 mean 316125.62890625
-> 316124.25390625. No new union failures over 1312 paired lanes.
This is a measured mean paid reduction, NOT official score improvement.
Full scan: 317994 paid; 4025 ten-CCX root conjunction chains. Direct
12-to-11-bit random root projection is unsafe at this scale.

## Joint projected residual oracle
For A,B,C,D of degree <=16 over F=GF(4096), R=AB+CD has degree <=32.
Use F extension K=F[theta]/(theta^2+theta+delta), delta=2048, Tr(delta)=1.
Three independent runtime fresh samples alpha=a theta+b, a,b uniform F
except a=0 folded to 1. Each alpha has mass <=2/2^24.
For fixed nonzero R, Pr[R(alpha)=0]<=2*32/2^24=2^-18.
The three evaluations are independent and jointly zero with probability <=2^-54.
Independent 56x72 binary Toeplitz T is sampled from 127 fresh HMR bits.
For any fixed nonzero concatenated 72-bit evaluation v, Tv is uniform:
condition on nonpivot seed bits; if j0 is first nonzero v index, distinct
causal pivots i+71-j0 determine all output rows bijectively.
Union bound on false positive <=2^-54+2^-56; zero residual always accepted.
At 102400 fixed-input tests union bound ~7.11e-12. This is NOT a guarantee
against adaptive residuals that depend on the random seed, nor a guarantee
of phase equality for arbitrary quantum superpositions or decoder errors.
The probability is over fresh independent classical outcomes for fixed
computational-basis inputs (and averaged for basis distributions).

Compute quotient coordinates using alpha^2=a alpha+q,
q=b^2+ab+a^2 delta. Shear high coefficients into first two words and restore.
For (u+v alpha)(s+t alpha), use us, vt and (u+v)(s+t);
coordinates are (us+q vt, (u+v)(s+t)+us+(a+1)vt).
Apply Toeplitz directly to the three rank-42 multiplier output vectors,
not to a materialized 72-bit product. Each product term is measured and
phase repaid using HMR; the output guard is factored 7 groups of 8.
Q=816+56+3+7+6=888. Paid=3*2*3*42+7*(7+6)+5=852.
Classical bits 42667, instructions 893750, HMR 1107.
Serialized KMB SHA256 293e3036f0ed728c6b269a282680dd2006d1a4900f1232d5864cd45c5b814eeb.
Rank42 basis-pair certificate (144 pairs) checked at emitter initialization.
Independent gate-list interpreter, four 128-lane tests (seeds 17,391,20261129,1243):
512/512 pass reference sketch, phase, full restored state; no observed collisions.
Reference complete-interpolation construction needs 33*2*42=2772 CCX for
multiplications alone, not an equivalent physical circuit measured head-to-head.
No verified seam for this 888Q kernel in adopted decoder. Do not subtract
1920 from the complete circuit's count. Only zero predicate is implemented;
arbitrary residual-dependent phase cannot be substituted by a zero fingerprint.

## Reproduction
The exact source archive is stored as base64 to accommodate the text-only
GitHub connector; checksum of decoded gzip tar is
39c17f92b885429e550b2a3d6d655db7032bab7892a371b107d07711620e806d.

```bash
base64 -d sources.tar.gz.b64 > /tmp/d10d11.tar.gz
echo '39c17f92b885429e550b2a3d6d655db7032bab7892a371b107d07711620e806d  /tmp/d10d11.tar.gz' | sha256sum -c -
mkdir -p /tmp/d10d11
tar -xzf /tmp/d10d11.tar.gz -C /tmp/d10d11
cd /tmp/d10d11
python3 joint_sketch.py --out joint_sketch.kmb
g++ -std=c++17 -O3 orbit_patch.cpp -o orbit_patch
g++ -std=c++17 -O3 extract_c.cpp -o extract_c
# Supply the exact adopted raw KMB with the hash above.
./extract_c adopted.kmb > regenerated_coeff.txt
cmp coeff.txt regenerated_coeff.txt
./orbit_patch adopted.kmb coeff.txt exact8.kmb 8
sha256sum exact8.kmb
# Optional full audit; fixtures are from the shared #349 archive.
g++ -std=c++17 -O3 -march=native -I. shadow/audit.cpp -o audit
./audit exact8.kmb shadow/panel0.bin exact8_ordinary.out
```

Lean file formalizes local Boolean repayment, causal pivot index and resource
identities; not a complete formal proof of either KMB or probability theorem.
CI will run local kernel reproduction and Lean checks; no official SDK,
102400-shot or private-salt full-circuit validation in this result.
Mean goal <316000 and zero dense/zero errors are unmet. Do not merge or submit.
