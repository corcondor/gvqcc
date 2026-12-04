# C45 Bank 5 — dual-support planted 96-product cover (research only)

Parent a416be9677bb07fa39ef45a527d4e2cf23a38851; official baseline 86c0abc609312096758b111f88ef4341ef098e4c (#639), 3202 paid/pass, 128Q. No adoption, main modification, or Kaggle submission.

## Joint cover redesign
For V = span(F,h_0,...,h_191) and V_S = span(F,h_{2i},h_{2i+1}: i not in S), rank(V)-rank(V_S) equals the dimension of functionals in V* annihilating F and all unprocessed pairs. This identifies short-support dual directions that release the future control span. A release in V does not guarantee a physical cut release unless the generated subspace and phase constraints are satisfied.

Old cover: four new target-aware runs reach cumulative generation rank 108, at most 11 completed pairs, no control-rank decrease. 640,320 tested dual candidates (duplicates possible), minimum found support 19, not a bound. Exact 3^8=6561 same-low-plane gauge variants: high residual rank 138 uniquely minimal, all nontrivial variants 139–146.

Tensor search over 2171 distinct normal subspaces found 49 rank-3 and 9825 rank-4 tensors. Among 896 seed options, enlarged the original coefficient space by three dimensions, imposed new annihilators preserving the complete columns and seed tiles, enumerated 1131 planes and selected a new 96-pair / rank-192 cover. All 179 high columns and 1219 legal cells pass projected mixed constraints.

Certificate: tensor 0x1d9d2c58ebb4c593164c99d962cb40163ab5da65a58b3060ecebb; full-column functional 0xc25b0a6bf02b46b17808042f7fa5287d annihilates F. New coordinate 0x2a supported on pairs 0,1,2. Their removal reduces control rank 129 -> 128. Four nonlinear lifts verified on 1219 legal cells; best high rank 138, free rank 14. Seven bridge directions and 131 independent high ANDs generate rank 145, all 192 controls available.

## Physical KMB receipts (independent exact replay, not official)
- Full bank: 231 paid, 181Q, 135 HMR, 52,211 instructions. Both directions over 1219 legal addresses, all value/address/workspace/phase coefficient errors zero; workspace clean. SHA256 91446e919d78668a78dbc422c4d041355fb458156f6e97eac46409901cd420c7. WIDTH FAIL.
- Streaming prefix: 110 paid, 128Q, 21 HMR, 13,974 instructions, cumulative high rank 109, 11 completed mixed products, 78 high scratch lines live. All checkpoint value/phase errors zero, workspace not clean. SHA256 3948dcab5095fab1813a43a466e9c9562862acc24c17e101717ba8a1ff694f79. INCOMPLETE. Four schedules reach rank 109 instead of 108, with 11/11/11/8 pairs done and cut 92 at stall.
- Multi-planting 2 through 6 independent dual directions, ten trial constructions, plane pool rank at most 152 (<192). No valid multi-planted cover found; this is not a general lower bound.

Research ZIP (148 files: source, KMBs, exact replay, certificates, upstream LICENSE/NOTICE) delivered separately, SHA256 08b4f3f9872a829036f715fe0f8f6f55fd6712d16328caba0a4fce3d80a694fd. The archive is not stored in GitHub in this commit.

## Blockers
Full 128Q Bank 5 and all-bank candidate not achieved; exact 3202 NPZ not recovered. Lean, KickMix and official evaluation not rerun. The 231-paid full bank is invalid at 181Q. Official best remains 3202. Future work should jointly select several dual directions and the annihilator constraints rather than greedily extending a fixed set of seed planes; preserve the achievable paired basis rank and the nonlinear pure-high lift.