# 32 rotation joint angle/control synthesis — NOT ADOPTED

Parent be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d, 36Q, 1420.5 expected paid, 33 generic rotations, cost 59677.768456151345. Original builder Syed Asad Ali (Apache-2.0). Retain upstream NOTICE/LICENSE. No raw KMB republished.

Native rotation ordinal20 (generic index16, native op7844) removed; ordinal31 (generic index27, op8295) replaced. All other 31 angles jointly refit. For residual e+Aδ+θh, margin m, θ=-t<0, define λ=1/t, γ=δ/t. Divide by t:
 Aγ-h+(e-T+m)λ<=0;
 -Aγ+h+(-e-T+m)λ<=0.
This eliminates binary/continuous multiplication exactly, not a big-M relaxation. Fixed-chart models restrict t to [.01, 2min(T)-2m] picoturns. At fixed m the Boolean parity and angle variables are jointly linear/integer constrained.

Actual full-domain sparse hinge-LP trials with existing ordinal31 control: m=1.1/2.5/4/6 pturns, needed changes 276/1142/3954/15489. These are particular feasible free-bit refits, not minimum counts or physically generated predicates. Gross extra paid budget 0.46865/5.77488/8.81264/11.43327. 9.02673657428 pturn free-bit optimum from prior run gives approx 14.07, not a guaranteed hardware budget.

At op8295 generated 985056 candidate expressions from 992 one/two-wire affine factors including disagreement gate; 29 saved LP tests, best sampled upper -2.11351562346. Not all generated expressions LP-tested. At 397 cuts no affine or quadratic replacement on two specific care panels (1576/1900 rows), not a joint-angle lower bound. 49 completed 5-to-4 rounding maps, 121 saved 3-bit masks, 24 affine 33R substitutions; no gain. Co-location sample found at most 3 of 5 low predicates affine-readable at any of those 397 cuts. Native ordinals20,31,21 at cut7848 have sampled expressions 1+q25,1+q31,1+q0+q15+q25.

Conventional MILP 1900 rows/242 chart words/795 variables; homogeneous reformulation 553 vars, both time-limited 10s for m=1.5/2.5/3.5 with 2/5/7 quadratic monomials; no incumbent, NOT a proof of infeasibility. LP dual leverage grows chart [25,31] by 0,29,24,26,9; arbitrary real phase-per-word full-domain numerical margin 3.18848→3.53395→4.10135→5.72894→6.31002→6.76292. Real table is not a one-rotation implementation. Binary chart [25,31,0,29] timed out.

Physical compiler: at 8295 q15 clean, b292 unused. Generate affine/quadratic h on q15 with X/CX/CCX; Z_POW on q15; HMR to b292; pay sign using conditioned NEG/Z/CZ. Exactly one CCX per quadratic monomial, no inverse CCX. Actual independent full-domain integer KMB audit on all 3,133,452 inputs and 1221 formal coins:

| trial | SHA256 | paid | R | restore | history phase | tolerance errors |
|---|---|---:|---:|---:|---:|---:|
| existing control | c00b8b33b70d41ad454529af9445eca046052c71c6cdb17ee9a4d27834cc8bde |1420.5|32|0|0|158|
| one product | 9998618ca36b09ba15dc3a3a49498c284ec36b3e228ec7b4263264f789ff00a4 |1421.5|32|0|0|466|
| HMR regression |4fe36091f7f6874623bee4b7d86d6889cd98bf97e152021b4f51ddd4a6ce5303|1420.5|33|0|0|0|

Regression margin 58803291 units (2^-64 turns), cost 59677.768456151345. 32R trials have no valid cost and are rejected. Full code, local binaries and JSON receipts in delivered chat archive invsqrt36_joint32_research_NOT_ADOPTED.zip. No official Native KickMix/both-salt rerun, no score improvement or submission/merge.

References: #685 physical 32R selector overbudget, #687 interval MIP, previous #688 fixed-control audits. Do not rerun fixed free-bit equality or claim speedup merely from fewer variables. Next solver should exploit homogeneous inequalities and dual cuts to select actual low-cost factor masks; cost and angle margin must be joint constraints.
