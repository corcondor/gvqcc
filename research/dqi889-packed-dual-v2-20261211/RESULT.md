# 889Q packed syndrome V2 — NOT ADOPTED

Parent: 18087805f6ab0cd2c2a88b817bb0a34b72c20859e3707197cadc345cb45b9579, earlier packed-syndrome experiment, NOT the production 315k decoder. This branch records full-circuit research, not a competition score or a general decoder.

V2 KMB SHA256 bdbf9eb3a3bb5fc6ca41ae451ca9435f8cd6500ccb108274c5f447d4b94ba0a2; 548375826 bytes. Compressed KMB SHA256 9f67fb3946bf981dead200dce97e46387452e6bb2e83c73e304c31730ed439ff (23730892 bytes). Full user archive GVQCC_889Q_bdbf9eb3_PACKED_DUAL_V2_NOT_ADOPTED.zip SHA256 de1f3b1bb638d04b95f544545e79fb2a68076a11c29a5294bd9c0be32060d3d9 (33220093 bytes). Includes exact complete compiler, macro generators, fixtures, independent replay, source archive, KMB, rejected trial and receipts. Binary archive is delivered separately in chat, not committed here. Source tar.xz SHA256 234e7a9f9c4a6a47ba98b00f1948d234c65a947b58e48fb4d87ff088897d170e.

889Q / 49153 classical bits / 60601561 ops / 916434 CCX + 4095 CCZ = 920529 executed paid / 157314 HMR.

## Algebra and adaptation
- #655 e56029ffbfd56d24cd727bd56c76089d41415082: reverse locator Q=x^35 P(1/x), W=x^34 N(1/x). Generate V=W/Q' mod Q with Q=A²+xB². At x=E[j], V(x)=x e_j. Transport x^-1 into public mask. Root scan 10 CCX + 1 CCZ per point, no pointwise variable inverse.
- #672 6483963a8f3d709504de4e7828683c8d4bdddaf8: deferred common projective scale in word73; 578→354 scaled words. Compact streamed inverse, 87 paid vs 66 wide, 12-bit scratch. Width 840 data +12 retired prefix+12 temporary output+12 scratch+12 gauge+1 flag. First physical trial clobbered retired prefix scratch; rejected. Fixed compact allocation restores all tested input states.
- #671 23cbd176bd7f65232ddf4bf4ba3c5914429101a6: directly return Laurent dual coefficients from recursive solve rather than reconstruct polynomial first. For monic X deg n,Y deg k,Z=Yq+r,T=(X mod Y)^-1 r mod Y,F=(Z+XT)/Y, F/X=T/Y+q/X+r/(XY). The residual contributes no first n Laurent coefficients, and q/X only the high d=n-k slots. Joint rank-three return applies directly to the two coefficient-dual RHS. CPU-only append-joint comparison increased 2362→2445 multiply macros; no separate physical append-joint KMB emitted. Direct recursive integration reduces to 1079 multiply macros, 354 scaled words,49 scale batches. 128 regular Bezout/reference and reverse tests agree.
- #394 09c4ae1cfaf848cc511f387ba22447b1724fe668: factor high_N's common leading coefficient and use balanced unit triangular multiply. Static macro cost chooses cutoff12 among 7 options; regular CPU64 cases agree.

## Measured full tapes
| tape | prefix/way | quotient/way | scan | paid |
|---|---:|---:|---:|---:|
| deferred_clean 1d55106b |379516|123676|45045|1051429|
| dual_recursive fa956276 |379516|69790|45045|943657|
| balanced_dual bdbf9eb3 |367952|69790|45045|920529|

Independent serialized KMB replay, not Native KickMix. Same three 64-input groups as parent, each 2 measurement seeds: phase errors 0/32/29, parent 0/15/32. Error count regressed 47→61 per 192 inputs. Independent 1024-input holdout each 2 seeds: regular CF 1/512, all-weight 104/256, forced degree-drop142/256 phase errors. Frontier mismatches respectively1/187/256. Across 2432 total new executions, restoration, scratch, public/private classical mask, scan-state, phase-seam and quotient measurement-debt mismatches zero. These seam checks do not prove decoder correctness. Fixed degree assumptions remain broken, including one regular CF input. No Native KickMix or official salts attempted. No adoption, merge or submission.

Phase section now184625 paid including both quotient passes; prefix735904 paid. To reach <315000 with unchanged phase section requires prefix roundtrip <130375. Priority is non-fixed-degree inexpensive raw-S→P,N extraction, not more pointwise Forney optimization.

Reproduce using provided full source archive and bash reproduce.sh (Python3,g++ C++20), which regenerates KMB and checks exact SHA and replay outcomes. Individual generation and replay steps were run; fresh archive batch reproduction not run at report time. PackedDual.lean contains 9 local algebra/degree/bit/count lemmas, not a whole-decoder proof; not yet executed locally. Upstream Apache-2.0 LICENSE/NOTICE retained, original Syed Asad Ali and contributors.
