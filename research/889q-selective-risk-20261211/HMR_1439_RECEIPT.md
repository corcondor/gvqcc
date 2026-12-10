# HMR boundary guard 1439 paid — research only, not adopted

Full parent reported SHA-256 61c7713015369f36f30b464253113cb68a5405c0d5a75efe8926db049ac82f85; full binary not obtained and not modified. Upstream boundary guard was rebuilt byte-identically from boundary_kernels.py; all 144 tensor basis products verified.

| Local kernel | Q | static paid | instructions | HMR | private classical bits | independent serialized replay | value/phase/dirty errors |
|---|---:|---:|---:|---:|---:|---:|---|
| old guard | 889 | 2877 | 101118 | 0 | 0 | 18432 | 0/0/0 |
| HMR guard | 889 | 1439 | 86239 | 22 | 13 | 18432 | 0/0/0 |
| HMR predicate phase | 889 | 1439 | 86244 | 23 | 13 | 18432 | 0/0/0 |

SHA256:
- old f83699b0d97cb7bec637ec6e32ea17d25bee54009f0da82f5dd74abcb17b60a4
- HMR guard 3f10a1b90e5e30fe2aa0bd13ad2f593030cb685d4e0ac513458f1197c7bb68a0
- HMR predicate phase f3b9d3db875124b31485e2fba90a57deeb7cdfe3e5b6757025814b0b32d4cd1a

The independent serialized-tape interpreter tested 6144 arbitrary live operands, all 4096 prescribed residual values plus 1024 extra zero and 1024 random residuals, three measurement seeds. All 889 qubits, phase, and private bit cleanup compared. The tested standalone generator, replay, original and new KMBs, receipt.json, and SHA256SUMS are in delivered GVQCC_889Q_boundary_HMR_1439_RESEARCH_ONLY.zip (SHA256 9f701bb6ba2f70ad0d0b28138ebcce98c64d8ba1fb41ff204cbbf97ba5a6e7e6). build_hmr.py is the equivalent compact regeneration route with byte-hash assertions; this repository variant has not been separately executed here.

R=b+sum_j A_j S_j. Using the rank42 tensor, R=b+sum_{j,t} v_t L_t(A_j)L_t(S_j). HMR of the 12-bit R contributes m dot R. Compute c_t=m dot v_t classically, repay each quadratic term via CZ_IF on live parity forms and the linear term via Z_IF. HMR and CZ_IF erase the AND-chain intermediates in reverse order. This cancels every measurement phase for each fixed measurement string without measuring a syndrome-dependent branch in the computational basis. The 1439 paid are 34*42+11. The flag variant XORs the nonzero-residual predicate into q888; the phase variant marks the predicate and restores q888 from a clean initial q888. Boundary interpretation assumes the prior recurrence contract. The guard flag remains a quantum flag and is not available for classical dispatch. Full flag cleanup may require a second guard evaluation. No integration, whole KMB, Native KickMix, Lean or fresh official shots. No claim to repair the generic short arm or reduce actual whole-circuit paid. No adoption, merge, or submission.

Budget illustration using prior default-salt counterfactual: 2877 paid once on the middle cohort lowered the short-arm allowance from 48072.28 to 29279.84 at 290k. 1439 paid in the same scenario leaves about 38673 paid. If a second guard evaluation is required, allowance about 29273 paid. The 285k target remains impossible for this particular added-guard scenario unless costs elsewhere fall; exact budget must be measured on the new full circuit.
