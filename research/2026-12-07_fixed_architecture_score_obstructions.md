# Fixed-architecture score routes: actual-byte rejection, 2026-12-07

Research only. New score improvement: NONE. No candidate promotion, no submission/merge. Two distinct routes screened on actual artifacts recovered from the user's Library. Do not repeat these fixed-contract screens as if they were new arithmetic synthesis.

## InvSqrt: absolute phase margin, fixed predicates

Parent SHA256 f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4, 297244 bytes; 36Q; 34975 instructions. Byte-for-byte roundtrip and exact BDD expected paid 1432.75 (CCX 1374.75 + CSWAP 54 + CCZ 4), HMR 1202.25. Parent saved official empty-salt receipt 200540928 shots, PASS, fee 60109.791993685794. This receipt is historical, not a new execution.

Independent bit-parallel replay on every legal x=1..3133452 with seed17: all input/ancilla restoration exact, no phase-tolerance failures; 33 generic rotation predicates. Using integer reference values (isqrt(2^130/x), target rounded to nearest unit, tol floor with shift25), min margin 58803290 units of 2^-64 turns = 3.1877327383647582e-12 turns. Prior parent phase margin is practically saturated by the fixed-predicate linear program.

Let F be the 3133452 x 33 binary matrix of generic rotation predicates at seed17, E=(phase-target) in 1e-12 turns, U=tolerance in same units. Solve maximize m subject to +/- (E+F delta) + m <= U and delta in [-1000,1000]^33. Constraint generation: 7495 initial rows (1500 smallest margins, first1000, 5000 equally spaced, deduplicated), then 7880 rows after adding 1000 worst margins. LP upper bound 3.18773283639304 in these scaled units; actual parent 3.1877327383647582. Numerical difference is <2 phase units, not an admitted gain. No actual candidate emitted.

Fix one existing small generic coefficient to zero while jointly fitting the other 32 with same bounded deltas. Upper bounds on margin (units 1e-12 turns), using 7880 constraints:
| rotation payload index | upper bound |
| --- | ---: |
|2|-55.4997991944|
|3|-927.423661812|
|12|-25.2873315901|
|13|-462.104089968|
|18|-2.11351562748|
|19|-113.049373975|
|30|-10.0972503473|
|31|-228.411087890|

All 8 are numerically infeasible under this bounded fixed-predicate contract. Not an exact LP certificate and not all HMR histories; do not infer impossibility for new predicates or larger coefficient changes. No new Lean/native/official run. Reproduce using archived native_kmb.py, inv_guard.audit, replay.replay(seed17) in InvSqrt_full36_direct_tail_NOT_ADOPTED.zip, integer reference_values from official verifier and scipy linprog(method=highs), then exact integer validation for any new candidate.

## Chemistry: global coefficient-orientation obstruction at fixed augmented Gram

Exact NPZ member SHA256 b11431443065a3a608113e94442a731925f050961093f4385183a678243c97b0 from GVQCC_score_verified.zip. R=9,B=127,C=45, ANGLE 128Q, paid/pass3185, historical fee242778329.13144565. W shape 9x127x45, H2_I shape 9x45. Form A_r by appending H2_I[r,:] as final row to W[r,:,:] (128x45). The verifier's lambda_h2 is (1/4) sum_r sum_c (sum_i |A_r[i,c]|)^2.

**Exact general proof**: for any real A with rows a_i,
4 lambda_h2(A) = sum_ij sum_c |a_ic a_jc| >= sum_ij |(AA^T)_ij|.
Equality holds iff for each row pair, all nonzero products a_ic a_jc share sign. Consequently if the parent achieves equality, *every* alternative coefficient factor B with the same augmented Gram BB^T=AA^T, not only square orthogonal column rotations, has lambda_h2(B)>=lambda_h2(A). This includes arbitrary new column bases/width with the same Gram. It is a lower bound on lambda_h2, not by itself on total chemistry cost when C/resources can change.

Exact sign check on all 9 groups using integer signs, not floating Gram subtraction:
P=(A>0), N=(A<0); positive=P P^T+N N^T, negative=P N^T+N P^T. No upper triangular row pair has both positive and negative counts in ANY group (9*8256 unordered including diagonal). Zero entry counts by group: 1215,1114,1022,1326,1248,1385,1304,1164,1250. Computed lambda_h2=268.5140310424713, sum of entrywise absolute Grams/4 agrees to floating arithmetic precision. The sign certificate establishes equality mathematically for the stored exact floating-point coefficients viewed as real numbers.

Before the certificate, screened 8910 two-column rotations at sign-change breakpoints and 300 selected three-column joint rotations via cross-products of up to 18 row directions followed by 2D breakpoint search; zero improvements >1e-9. These numerical screens are redundant once the exact sign certificate is known; do not repeat them. The proof rules out reducing lambda_h2 by preserving each augmented Gram, independent of dimension of the rotation. It does NOT rule out changing the Gram, changing decoded vector dictionary, lowering C through alternative factorization, changing heuristic costs, or new circuit synthesis. The physical first/second-body error and energy-gap quantities remain invariant for same-width orthogonal joint rotation of W and H2_I; this is not a new full verifier check.

Minimal reproduction (Python/NumPy):
```python
import zipfile, hashlib, io, numpy as np
with zipfile.ZipFile("GVQCC_score_verified.zip") as z:
    raw=z.read("dfthcsos/submission.npz")
assert hashlib.sha256(raw).hexdigest()=="b11431443065a3a608113e94442a731925f050961093f4385183a678243c97b0"
with np.load(io.BytesIO(raw)) as p:
    A=np.concatenate([p["W"],p["H2_I"][:,None,:]],axis=1)
for a in A:
    P=(a>0).astype(np.int16); N=(a<0).astype(np.int16)
    assert not np.any(((P@P.T+N@N.T)>0)&((P@N.T+N@P.T)>0))
print(.25*np.sum(np.abs(A).sum(1)**2))
```

No new KMB or NPZ emitted. Native KickMix is not installed in this runtime; Lean not run; no official score claim. The proof is mathematical, not a Lean-certified theorem. No private artifact bytes committed. The research objective remains new verified score, not collecting negative experiments.
