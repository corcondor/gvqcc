# 有限テンソル幾何：q23/P5の不変量とアフィン座標不変の下界

Research only, NOT ADOPTED. Parent be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d, 36Q, 33 general rotations, 1420.5000 expected paid. Original builder Syed Asad Ali (Apache-2.0); preserve upstream NOTICE/LICENSE. No raw KMB republished, no new candidate, official rerun or score.

## Source / scope
[Euclidean geometry in the asymptotic spectrum of tensors (OpenAI, Nov 24)](https://github.com/openai/math/tree/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026), [Arithmetic tensor geometry (Dec 11)](https://github.com/openai/math/tree/main/preprints/Arithmetic-tensor-geometry-December-11-2026), and [PR687](https://github.com/corcondor/gvqcc/pull/687). Their tensor restriction/placement viewpoint motivates this finite Boolean evaluation model. No asymptotic tensor price or arithmetic norm theorem is invoked as a paid lower bound.

## 1. New exact selector relation
At 13764 (before HMR q23 b1403):
    z=q23=(1 XOR q5)(1 XOR q6)(1 XOR q10)(1 XOR q24)q26
    h=z*q8.
All 3,133,452 legal inputs and all formal HMR histories via data-only ANF check; support z=91,894, h=21,725. Also checked on the full capture at 13527 and 13685 (late-only guard). Actual production: 13411–13414, four CCX, three intermediate HMRs. Actual cleanup: 13764–13781, two CCX and one CCZ under b1403, expected 1.5 paid. Thus P5=1 entails q5=q6=q10=q24=0 and q26=1. This is conditionally clean, not free classical conditioning.

## 2. Finite evaluation tensor
Let V be the affine span of all live data-functions on the actual care set. Define P_d(V) as the span of products of at most d factors in V. This filtration is invariant under affine basis changes. A fixed classical branch with X/CX/SWAP, Z/CZ/NEG, HMR and at most two paid CCX/CSWAP/CCZ has Boolean phase degree at most four in entrance data. Two data products P=ab, Q=(c+alpha P)(d+beta P) obey P²=P, Q²=Q; every quadratic phase observer lies in P_4. One data product and one CCZ also has degree <=4; two CCZ have degree <=3. A single paid operation has degree <=3. This excludes other phase synthesis, nonlinear data added from outside the cut, and changed boundary trajectory.

For two data products, the leading quartic class lies in pi_4(u wedge v wedge Lambda² V0), where V0=V/constants and pi_4 evaluates modulo P_3 on the care set. This uses the squarefree associated graded Boolean algebra in characteristic 2. Each nonzero factor line u must individually admit the target in pi_4(u wedge Lambda³ V0). Enumerate lines first, then compatible planes. This is a necessary tensor-incidence test; no physical schedule follows solely from membership.

## 3. Exact actual-data dual certificates
- **Selector repayment:** 3528 legal witness inputs, all q8=h=0, cut 13765 after q23 HMR. XOR of every degree<=4 monomial in all remaining physical wires =0, XOR z=1. 7547 nonzero-wire monomial tests including constant. Thus no <=2-paid sign repayment on b1403=1 from unchanged cut, even with arbitrary affine changes of all live wires and retaining h alone. At least 3 paid on that branch, expected >=1.5 for the isolated fair-HMR cleanup, matching incumbent. Early nonlinear cache, external repayment and alternative trajectory escape the model. No whole-oracle lower bound.
- **C8 repayment:** 588 legal witness inputs at 13685 in late-only guard, all degree<=3 monomials XOR to 0, target C8 XOR to 1 (1351 tests). Thus one paid gate insufficient in the stated sign model, even using all live affine coordinates. Two gates with arbitrary live affine factors remain open.
- **Cache width:** 62 actual inputs at 13575; rank[1,q0..q35]=37, augmented rank with all 25 proper selector products of degrees 2,3,4 =62. Hence all 25 directions independent modulo parent frame. Any nonzero linear combination retained together with *all* old data via affine encoding forces >=37Q. Not an information-theoretic bound or arbitrary nonlinear width bound.

The exact compressed input lists and digests are in [witnesses.json](witnesses.json). [verify_tensor_certificates.py](verify_tensor_certificates.py) independently verifies directly from the supplied KMB rather than trusting elimination output. Local original verifier scripts passed. This GitHub packaging has not run in CI.

## 4. New restricted multi-helper experiments
Full-domain C8 active8 chart: 217 care words, ranks P3=93/P4=163, target outside P4. With q9: 340 words, ranks130/253, target **also outside P4**. Earlier 317-row sample quartic feasibility was a false lead, not full-domain success.
34284 h-enriched legal-input panel: active8 + all 24 individual remaining live wires and all 276 pairs; **301/301 degree-four failures**. Includes 0,1,2 helpers. This is a rigorous rejection for these coordinate sets, not for arbitrary affine helper combinations or >=3 helpers. The implemented line/plane test is unnecessary for these failures; no compatible quartic classes reached it.
All-live quartic chart (16000 sampled inputs) does fit; do not assert 3-paid C8 lower bound.
Separate symbolic cache survey 16343 inputs, [13425,13631), 35 full-rank cuts. All 25 proper products blocked at each; combined constraint rank25. The 62-row deterministic cut proof is the stronger succinct certificate.

## 5. New constructive escape criterion
K=(1 XOR q5)(1 XOR q6) is already produced at 13411. If K survives until q23 HMR, z=K(1 XOR q10)(1 XOR q24)q26, so one CCX (t=K*(1 XOR q10)), one CCZ(t,1 XOR q24,q26), then HMR t with free CZ correction implements z repayment for two paid instead of three. Gross expected saving 0.5, before actual cache transport/erasure; not achieved.
Rank62 proves retaining K by mere affine packing of unchanged state is impossible. Need replace an original direction by nonlinear representation, solve its data and phase observers jointly. The earlier identity P10=p1 XOR (1 XOR q8)(q20 XOR q24) permits P10 cleanup without h. But replacing p1 by L*q8 introduces delta hL on 18506 inputs; p3/p4/Y9 changes on 9569/9493/5469 respectively. Must change downstream generation jointly, not add independent repair. No new paid-saving circuit yet. Do not rerun fixed 8/9-variable C8 search or fixed original cache layout.

## Reproduce
Place both owner-supplied KMBs in parent gemini-invariants/ beside repro.py. Run python tensor-geometry/verify_tensor_certificates.py --full (NumPy required). This validates 3 certificates and all selector inputs. The chat research archive separately includes the complete capture, C++ GF(2) elimination, multi-helper screen, quotient and cache audit code and receipts (without binaries). No main merge/submission/official rerun.
