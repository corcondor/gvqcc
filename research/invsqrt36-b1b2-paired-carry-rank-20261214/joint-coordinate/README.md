# B1+B2 joint arithmetic/HMR redesign, 2026-12-14 JST

**Research-only physical rewrite. No additional score saving, not adopted.** No Kaggle submission, no main merge.

## Pinned circuits and validation
- Upstream #691 at afb93255c672cf9f0aac53907779622240d44222 (1420.375 paid).
- Independent parent: `invsqrt36_1419_3750.kmb`, SHA256 40dc0aa0e1258251e112697fb117f69c072cf680738ee09c811d803d2fc5dd39.
- New physical circuit: `joint_local_phase.kmb`, SHA256 1b8fb0f3099079062fd63cd8a0157bf357b8383a11d8b560d38a65d8a42b0ea7.
- Both binaries recreated from the pinned upstream and Git blob IDs checked against local output (8f9341b211a1564b6b81c5214c1ddeb9e8c72549, 08dd0f5f374dde21904327fae55052175da61c54).
- 36Q, 33 arbitrary rotations, expected paid 1419.375, expected T 5.5; candidate 20637 ops versus parent 20631. Expected cost unchanged 59637.268456; no new official cost or Kaggle score. Full 3,133,452-input independent native data restoration PASS; 47 zero-history rotation masks and total sign equal, 1217 formal measurement variables, zero nonconstant total mod8 coefficients. KickMix official verification not run.

## 1. Joint redesign, implemented
On the original 40dc... parent, replace native [4394,4422), keep the four carry coordinates on q9,q7,q27,q21; erase the first three in descending order. For original operand a, data h, incoming carry c, updated sum s=a XOR h XOR c:
`carry=c XOR (a XOR c)(s XOR a)`.
The HMR debt therefore uses only Z/CZ after the sum is updated. b279 is also locally cleared using q12 XOR q3*q12 at the original b279 measurement. Remove all later consumers of b274,b275,b276,b279 (including their XOR contributions to b476/b477 and reverse Z corrections). Nonlocal B1+B2 history variables reduced 8→4; HMR count unchanged. This is a full physical tape transformation, not just a Boolean truth-table proposal. Cost neutral.

## 2. New arithmetic coordinates
Actual forward and inverse 1357-state care charts obtained separately from all inputs.
Let H=q3+2q4+4q19+8q2+16q11, F=29+q33+4q24+(1+2q8)(q12+2q20)+5q8+q0.
Forward 6-bit output on q3,q4,q19,q2,q11,q23 is ((H+F) mod64) XOR 10; inverse 5-bit output is ((H+F) mod32) XOR 7, where H and F refer to their own respective entry charts. These two equations were independently evaluated over their respective care sets.
For all 64 operand inputs, (F+2) mod32 is realizable with four products; F mod32 needs at least five in this six-coordinate Boolean model and has a five-product witness. The four-product closure also excludes shifts 1 and 3, not unrestricted higher-order joint circuits. The +2 shift cannot be discarded: in the direct adder the next signed carry can be -1,0,1. Full live affine chart tests showed H±2 bits0..2 are affine but bits3,4 are not. The six-coordinate four-product result is not an 8-paid physical adder.
Equivalent integer identity F=26+A+B+q0 with A=q33+2q12+4q20+8q8 and B=(1 XOR q12 XOR q8)+2(1 XOR q20 XOR q8)+4q24. Enumerated two affine row decompositions across constants and widths, and tested 220 carry-save layouts for a joint reduced high-carry representation. No successful lower-paid layout. A different sparse two-product extension failed; a wider multi-stage network search was interrupted and remains open.

## 3. Prior-window shared observable
The value t measured on q9 as b1407 at native 13924 satisfies the exact full-domain equality t=1 XOR ((1 XOR H4)*K4), where H4/K4 are inverse input/output q11. Both endpoints jointly give a quadratic compensation; neither endpoint alone suffices in the 11-coordinate chart. The phase is potentially removable by a cross-boundary schedule, but holding t and replacing a top carry by an affine function on H4=1 failed even with all entrance wires and the other seven products. Seven eligible earlier unconditional measured functions tested against nine inverse products (63 cases), zero direct affine replacements. Do not claim that a one-product reduction or a general impossibility proof has been achieved.

## Reproduce
`python build_joint.py` using the pinned local parent and upstream #691 native_kmb.py; assert exact SHA256. Independent all-domain native proof scripts and broader search experiments are in the separately supplied research archive. `receipt.json` records the observed result.

Original circuit builder Syed Asad Ali, Apache-2.0, preserve repository NOTICE and LICENSE, including #691 NOTICE.md. This is not an official verifier release or an adoption.