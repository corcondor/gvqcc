# InvSqrt: 1422.75 -> 1421.25 expected paid (37Q, research only)

2026-12-05. Preserve original Syed Asad Ali/upstream attribution and Apache-2.0 LICENSE/NOTICE. No merge, adoption or Kaggle submission.

Recovered the exact owner-designated archive `InvSqrt_1422_75_paid_37Q_research.zip` (SHA256 b238ffd87d5a6df63833b08807cdd2b8e2ee7090b55c096243235ea4b6d3e8a5), reproduced the 14-block 37Q KMB byte-identically from its 36Q parent, then physically substituted three additional disjoint late carry blocks. See receipt.json for exact SHA256s and independently replayed results. All parent offsets are on the actual 37Q tape. 37Q, exact BDD expected paid 1422.75 -> 1421.25, expected CCX 1365.25 -> 1363.75, expected HMR 1185.75 -> 1181.25. Static paid 1574 -> 1572, static HMR 1368 -> 1367, ops 33434 -> 33764. The three local arbitrary-data/all-local-coin ANF/BDD checks pass, assuming certified clean scratch. HMR coins in untouched regions retain their existing identities. q29 is excluded (rare nonzero). Existing q36 is clean at the end of the earlier certified 14 blocks and is untouched until the late region; q27 at the final late cut and q35 in the prior cut are proven zero by a local ANF propagation from unconditional HMR. All 3,133,452 legal x with two independent measurement histories (6,266,904 comparisons) agree in restoration, sign, rotations and numerical phase tolerance. Not an all-history whole-circuit proof, not native KickMix or official verification.

The exact 36Q control is unchanged (1433.25). In-place carry push/pop with frozen data frames searched 4,184 states at 3 clean hosts and depth 2, no paid gain (10.25/block); 4 hosts give 9.5. This is not a universal lower bound. The exact quadratic debt audit on 99 carry subsets found no new free masks. Direct CCZ repayment and consume-to-sum model tests also did not improve the restricted DP. Do not claim any competitive score gain from this 37Q result.

## Reproduce

Extract the separately provided archive (SHA above) to a local directory. Put extend_carry.py alongside native_kmb.py, inv_guard.py, emit_carry.py, block37.py, carry_dp_base.py and verify_carry.py. Run:
```
python emit_carry.py retired.kmb reproduced37.kmb
python extend_carry.py reproduced37.kmb carry37_extended.kmb
python verify_carry.py reproduced37.kmb carry37_extended.kmb
python extend_carry.py retired.kmb carry36_control.kmb
python carry_inplace_dp.py 7 3 22 2
```
The original archive and binaries are not committed here. The result is a research checkpoint; no official qualification, Lean run or native KickMix run is claimed.
