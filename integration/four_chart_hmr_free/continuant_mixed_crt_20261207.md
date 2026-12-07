# Mixed-degree CRT continuant action (2026-12-07)

Research only. Owner-pinned baseline remains 315792.03515625 expected executed paid, 900Q, SHA256 7c819f9f7c7e5e2909fb9a932cabdbff2fb4d52b66b7eb81d617029a2a26a4d9. #660 rejected. No official evaluation or submission.

## New arithmetic, not a repeat of transfer-matrix search
Decoder slice SHA256 a7aa01c6ec22b118ea73612180eb0bfb271d39fe9e0463e8f64d13738e66c571 (49,446,558 ops). Reidentified 26 old #596 stage CCX sequences by opcode and quantum operands, last stage full 52,154 op sequence matched modulo classical IDs at slice [12125665,12177819). Tail 11 begins at first paid op 11738247 and contains 13,398 CCX. This mapping is not an ABI/measurement-binding proof.

For supplied transfer coefficients, R=T00 P+W0 T01 Q, S=T10 P+W0 T11 Q. Degrees R=33, S=32. Use 28/27 ordinary evaluations and three degree-2 places, normalized W0,W1,Wlast = X^2+cX+1 for c=2633,2623,2713. All 12,288 root tests pass (no roots); each place exploits a rank-one stage. Product counts at degree-2 places 2,3,3 in GF(2^24), cost 99 per product. Ordinary products (28+27)*2 cost 42. Exact interpolation checked 2,245 entries, GF24 multiplication 576 basis pairs per place. No division by data-dependent nonunit. Old local application 130*42=5460 paid; two places 5451; three places 5412 (saving 48). Native KickMix 1.0.0, SHA 3f505732bb3a6427079ef8e2ba9f51bc22a986d3bf02a364f6c033eefd3c37d2, old/new each 256 shots, zero value/workspace/phase mismatch. Fixture width 1944Q (supplied coefficients and dirty outputs), candidate 48 HMR, 3528 CZ. Transfer construction/retirement not included. Nominal terminal-11 arithmetic model 13398 -> 138*42+5412=11208 before coefficient cleanup, not a full-tape saving.

## Elliptic curve experiment
E: y^2+y=x^3 over GF4, L(6O) to L(12O); 9 rational places (including O), one degree-3 place, degree-6 target. Evaluation rank24 over GF2, target rank12, 144 basis-product checks. 9*3+15=42 products; alternative tensor not cheaper than existing rank42. Native 36Q dirty-target test 1024 shots per variant, zero value/phase errors, both 42 paid. Reject as an optimization. MixedCRT.lean verifies local Boolean rank-one identities, phase identity, resource arithmetic and concrete 144-pair elliptic tensor certificate; not a formal proof of the full decoder.

## Status
New admitted full-circuit paid reduction: 0. The 48 local paid reduction cannot be deducted from 315792.03515625. Full 900Q coefficient layout and measurement-safe cleanup are unresolved; stress and memory admission gates remain. The actual KMB fixtures, compiler sources, hashes, native logs, and mapping code are in the companion research archive; no private full circuit is published. No merge or submission.
