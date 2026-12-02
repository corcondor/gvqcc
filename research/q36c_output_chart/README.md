# Output-directed persistent chart accumulation (research only)

Base #632 raw KMB SHA256 097c6fb278a0434a5a1176d329f7ea3717de99eea99b912cebde50a0c48e6f2f (exactly regenerated). Child raw SHA256 1c0b6c1a76c31b44d9cd5a399b3f9029ce30432f67936f939aa04ce3a08a3548.

Actual native KMB splice on base interval [396686998,397396936), zero-based end-exclusive. Parent region 709938 ops, child 403518. Width 900Q; clean at entry 47, min 11. CCX 12390 unchanged, HMR 240 unchanged, 240 original measurement IDs/order preserved. CX 690949 -> 384301. Full tape 437507046 -> 437200626. The emitter reduces chart-reset CNOTs 585178 -> 290992 on 295 products. No transfer matrix materialized. This does NOT achieve the 245-product block algorithm.

Independent local 1024 and Native local 1024 comparisons passed for arbitrary boundary inputs under original clean-wire precondition and original measurement sequence. Compared all 900 quantum wires, 432 touched classical bits, and phase. Complete native KickMix 1.0.0 replay with official sampler, 8x256, seed 20261202612. Both total paid 647313559, mean 316071.07373046875. All four matched 512-shot paid means: 316055.46875, 316076.8203125, 316046.248046875, 316105.7578125. 0 observed value/phase errors. Aggregate confidence upper bound 0.04239671930142635 < 0.0625. Per-group sample confidence insufficient. This uses balanced-scope streaming, not the unmodified official CLI; no official 102400-shot run, no score or reaction depth claim. Paid gain = 0.

## Reproduction

Use #633's original fused rolling compiler and exact reference files / #622 parent (raw SHA256 57057301eb847342f96441f0ae543f6192e3b52718ff1c6f0161ee276199d852) from its source archive. The exact #632 five-shift base was reproduced from its snapshot source archive. In the integration script, import accumulator.build_accumulator and set fused.add_prod = build_accumulator(fused.TENSOR, fused.comb, fused.bits). Set latest_audit.LO=396686998, latest_audit.HI=397396936, and latest_audit.LATE to the exact #632 raw KMB. Set the original expected base digest in the integration script to the exact #632 SHA above. Then run the existing local comparisons and splice. The same full replay wrapper from #632 and its pinned sampler is used on the child. Keep original source/notice/license. The supplied accumulator is the drop-in emitter refactor, not a standalone circuit compiler.

Lean 4.35.0 proof CI passed: https://github.com/corcondor/gvqcc/actions/runs/46964659440/job/143762079008 (13 named theorems; no sorryAx or trustCompiler; standard propext, Classical.choice and Quot.sound used in witnessDegree). Covers local algebra and finite basis certificates, not full circuit formal verification.

## Further mathematical obstruction

For an arbitrary linear polynomial A and polynomial P of length n, the K-bilinear output flattening of AP has rank n+1: every output monomial can be obtained by multiplying monomial basis inputs. Thus any independent-stage K-bilinear evaluation model requires 25+...+34=295 K-products on these ten stages. This is NOT a lower bound on binary CCX rank or across-stage fusion. A restricted curve search and 10.8M randomized scalar tensor flips did not improve 42; this is not an impossibility proof.

References: #629 (projected Strassen), #630 (determinant adjugate), #632 (snapshot five-shift), #633 (rolling fusion); Dumas and Grenet, Fast in-place accumulation, DOI 10.1016/j.jsc.2025.102523; Amy and Ross, Phase-state duality in reversible circuit design, DOI 10.1103/PhysRevA.104.052602; Wang, Automated Lower Bounds for Bilinear Complexity over Finite Fields, arXiv:2603.07280.

No main merge or submission. No new paid record.
